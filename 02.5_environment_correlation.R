################################################################################
# 02.5_environment_correlation.R  -  CENTROID-FILTERED PIPELINE (run after 00)
#
# Correlation structure of all environmental variables at the collection sites:
#   - Pearson and Spearman correlation matrices, and every pair with |r| >= r_high
#   - groups of redundant variables (hierarchical clustering on 1 - |r|), with one
#     suggested representative per group
#   - VIF pruning (same rule as script 05)
#   - effective number of independent variables (Nyholt 2004; Li & Ji 2005), the number
#     to correct for when results are combined across variables
#   - environmental PCA coloured by genetic cluster, with loadings
#
# Outputs: results/02.5_environment_correlation/ (tables + figures, PDF and PNG)
################################################################################

CFG <- list(
  env_csv    = "data_filtered/millet_extracted_bioclim_values.csv",   # SampleID + environmental variables
  coords_csv = "data_filtered/sample_coordinates.csv",                 # SampleID, Latitude, Longitude, Population
  exclude    = c("latitude", "longitude", "Latitude", "Longitude", "lat", "lon", "elevation_source"),
  r_high     = 0.8,        # |r| at or above this = highly correlated pair / same group
  vif_max    = 10,         # VIF pruning threshold (script 05 uses the same value)
  out_dir    = "results/02.5_environment_correlation",
  dpi        = 600
)

need <- function(p) { m <- p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
                      if (length(m)) install.packages(m, repos = "https://cloud.r-project.org") }
need(c("ggplot2", "dplyr"))
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
dir.create(file.path(CFG$out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
tab <- function(f) file.path(CFG$out_dir, f)
msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
save_gg <- function(name, p, w, h) {
  ggsave(file.path(CFG$out_dir, "figures", paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(CFG$out_dir, "figures", paste0(name, ".png")), p, width = w, height = h, dpi = CFG$dpi, bg = "white")
}
lab <- function(v) { v <- sub("wc2\\.[01]_30s_", "", sub("_M_sl1_1km_ll|_M_sd1_1km_ll", "", v)); toupper(sub("^bio_?0?", "BIO", v)) }

# ---- data ----------------------------------------------------------------------------
env <- read.csv(CFG$env_csv, check.names = FALSE, stringsAsFactors = FALSE)
idc <- intersect(c("SampleID", "sample_id", "Sample", "ID", "Accession name"), names(env))[1]
if (is.na(idc)) idc <- names(env)[1]
vars <- setdiff(names(env)[vapply(env, is.numeric, logical(1))], c(idc, CFG$exclude))
vars <- vars[apply(env[vars], 2, function(x) sd(x, na.rm = TRUE) > 0)]
E <- as.matrix(env[vars]); rownames(E) <- env[[idc]]
for (j in seq_len(ncol(E))) E[is.na(E[, j]), j] <- median(E[, j], na.rm = TRUE)
msg("Variables:", ncol(E), "| accessions:", nrow(E), "| unique environments:", nrow(unique(round(E, 6))))

# ---- correlation matrices and highly correlated pairs ---------------------------------
Rp <- cor(E, method = "pearson"); Rs <- cor(E, method = "spearman")
write.csv(round(Rp, 4), tab("correlation_matrix_pearson.csv")); write.csv(round(Rs, 4), tab("correlation_matrix_spearman.csv"))
ut <- which(upper.tri(Rp), arr.ind = TRUE)
pairs <- data.frame(var1 = vars[ut[, 1]], var2 = vars[ut[, 2]], pearson_r = Rp[ut], spearman_rho = Rs[ut]) %>%
  mutate(abs_r = abs(pearson_r)) %>% arrange(desc(abs_r))
hi <- pairs %>% filter(abs_r >= CFG$r_high)
write.csv(hi %>% select(-abs_r) %>% mutate(across(where(is.numeric), ~ round(.x, 3))), tab("highly_correlated_pairs.csv"), row.names = FALSE)
msg("Pairs with |r| >=", CFG$r_high, ":", nrow(hi), "of", nrow(pairs), sprintf("(median |r| over all pairs = %.2f)", median(pairs$abs_r)))

# ---- groups of redundant variables --------------------------------------------------------
hc <- hclust(as.dist(1 - abs(Rp)), method = "average")
grp <- cutree(hc, h = 1 - CFG$r_high)
mean_abs_r <- sapply(seq_along(vars), function(i) { g <- vars[grp == grp[i]]; if (length(g) < 2) NA else mean(abs(Rp[vars[i], setdiff(g, vars[i])])) })
groups <- data.frame(variable = vars, label = lab(vars), group = grp, group_size = as.vector(table(grp)[as.character(grp)]),
                     mean_abs_r_within_group = round(mean_abs_r, 3)) %>%
  group_by(group) %>% mutate(representative = if (n() == 1) TRUE else variable == variable[which.max(mean_abs_r_within_group)]) %>%
  ungroup() %>% arrange(group, desc(representative))
write.csv(groups, tab("variable_groups.csv"), row.names = FALSE)
msg("Groups of variables correlated at |r| >=", CFG$r_high, ":", length(unique(grp)))

# ---- VIF pruning (as in script 05) -----------------------------------------------------------
vif <- function(X) { X <- scale(X); sapply(seq_len(ncol(X)), function(j) 1 / (1 - summary(lm(X[, j] ~ X[, -j]))$r.squared)) }
keep <- vars
repeat {
  v <- vif(E[, keep, drop = FALSE]); if (max(v) <= CFG$vif_max || length(keep) <= 2) break
  keep <- keep[-which.max(v)]
}
write.csv(data.frame(variable = vars, label = lab(vars), kept_after_VIF = vars %in% keep,
                     VIF_final = ifelse(vars %in% keep, round(vif(E[, keep])[match(vars, keep)], 2), NA)),
          tab("VIF_pruning.csv"), row.names = FALSE)
msg("Variables kept after VIF <=", CFG$vif_max, ":", length(keep))

# ---- effective number of independent variables ------------------------------------------------
lam <- eigen(Rp, symmetric = TRUE, only.values = TRUE)$values; lam[lam < 0] <- 0; M <- length(lam)
meff <- data.frame(
  measure = c("Variables", "Nyholt (2004) Meff", "Li & Ji (2005) Meff", "PCs for 90% of variance", "PCs for 95% of variance",
              "Groups at |r| >= r_high", "Kept after VIF pruning"),
  value = c(M, 1 + (M - 1) * (1 - var(lam) / M), sum((lam >= 1) + (lam - floor(lam))),
            which(cumsum(lam) / sum(lam) >= 0.90)[1], which(cumsum(lam) / sum(lam) >= 0.95)[1], length(unique(grp)), length(keep)))
meff$value <- round(meff$value, 1)
meff$note <- c("", "", "Recommended: correct across variables with alpha / Meff (Li & Ji)", "", "", "", "")
write.csv(meff, tab("effective_number_of_variables.csv"), row.names = FALSE); print(meff[, 1:2])

# ---- figures: clustered correlation heatmap ------------------------------------------------------
ord <- vars[hc$order]
hm <- expand.grid(v1 = ord, v2 = ord, stringsAsFactors = FALSE); hm$r <- Rp[cbind(hm$v1, hm$v2)]
hm$v1 <- factor(lab(hm$v1), levels = lab(ord)); hm$v2 <- factor(lab(hm$v2), levels = rev(lab(ord)))
p <- ggplot(hm, aes(v1, v2, fill = r)) + geom_tile() +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1, 1), name = "Pearson r") +
  labs(x = NULL, y = NULL, title = "Correlation among environmental variables at the collection sites",
       subtitle = sprintf("%d variables; %d pairs with |r| >= %.1f; effective number of independent variables (Li & Ji) = %.1f",
                          M, nrow(hi), CFG$r_high, meff$value[3])) +
  theme_minimal(base_size = 8) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), panel.grid = element_blank())
save_gg("environment_correlation_heatmap", p, 11, 10)

# ---- environmental PCA coloured by genetic cluster --------------------------------------------------
pc <- prcomp(E, scale. = TRUE); ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
sc <- data.frame(SampleID = rownames(E), PC1 = pc$x[, 1], PC2 = pc$x[, 2])
if (file.exists(CFG$coords_csv)) {
  co <- read.csv(CFG$coords_csv, stringsAsFactors = FALSE)
  pcol <- intersect(c("Population", "Region", "Cluster"), names(co))[1]
  if (!is.na(pcol)) sc$group <- factor(co[[pcol]][match(sc$SampleID, co$SampleID)])
}
if (is.null(sc$group)) sc$group <- factor("all")
ld <- data.frame(v = lab(colnames(E)), x = pc$rotation[, 1], y = pc$rotation[, 2])
ld <- ld[order(-(ld$x^2 + ld$y^2)), ][1:min(15, nrow(ld)), ]
s <- 0.8 * max(abs(sc[, c("PC1", "PC2")])) / max(abs(ld[, c("x", "y")]))
p <- ggplot(sc, aes(PC1, PC2)) + geom_point(aes(colour = group), alpha = 0.8, size = 2) +
  geom_segment(data = ld, aes(0, 0, xend = x * s, yend = y * s), arrow = arrow(length = unit(0.15, "cm")), colour = "grey30") +
  geom_text(data = ld, aes(x * s * 1.08, y * s * 1.08, label = v), size = 3, colour = "grey20") +
  scale_colour_manual(values = c("1" = "tomato", "2" = "orange", "3" = "lightblue", "4" = "olivedrab"), na.value = "grey60", name = "Genetic\ncluster") +
  labs(x = sprintf("Environmental PC1 (%.1f%%)", ve[1]), y = sprintf("Environmental PC2 (%.1f%%)", ve[2]),
       title = "Environmental space of the collection sites", subtitle = "Arrows: the 15 variables with the largest loadings") + theme_bw()
save_gg("environment_PCA_by_cluster", p, 8, 6.5)
write.csv(data.frame(PC = seq_along(ve), percent_variance = round(ve, 2), cumulative = round(cumsum(ve), 2)), tab("environment_PCA_variance.csv"), row.names = FALSE)
write.csv(round(pc$rotation[, 1:5], 4), tab("environment_PCA_loadings.csv"))
msg("Done ->", normalizePath(CFG$out_dir))
