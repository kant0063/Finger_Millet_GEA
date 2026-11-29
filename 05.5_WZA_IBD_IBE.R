################################################################################
# 05.5_WZA_IBD_IBE.R  -  CENTROID-FILTERED PIPELINE (run after 04 and 05)
#
# (A) Weighted-Z analysis (WZA; Booker et al., 2023, PLoS Biology 21:e3002021):
#     per-SNP association P-values are combined into genomic windows,
#         Z_W = sum(w_i z_i) / sqrt(sum(w_i^2)),  z_i = qnorm(1 - p_i),  w_i = pbar_i (1 - pbar_i)
#     (pbar = allele frequency), and Z_W is standardised for the number of SNPs per window
#     (mean and SD fitted across all windows) to give a window P-value. Windows are
#     tiled at the sub-genome LD decay distance. Applied to the EGWAS P-values (model used
#     in script 04) and to the LFMM2 P-values of the full panel and the Africa/Asia subsets.
# (B) Isolation by distance (IBD) vs isolation by environment (IBE):
#     genetic distance (allele-sharing) against geographic (great-circle km) and environmental
#     (Euclidean, scaled VIF-selected variables) distance, with multiple matrix regression with
#     randomisation (MMRR; Wang, 2013) and Mantel / partial Mantel tests, for the full panel,
#     Africa, Asia and each genetic cluster with >= min_n accessions.
#
# Inputs : results/04_environmental_GWAS/output/egwas_results.RData
#          results/05_pRDA_FST_LFMM2/results/lfmm_<set>.rds, fst_per_locus_WC.csv, tables/environmental_variables_VIF.csv
#          data_filtered/finger_millet_filtered.vcf, data_filtered/sample_coordinates.csv
# Outputs: results/05.5_WZA_IBD_IBE/
################################################################################

CFG <- list(
  egwas_rdata = "results/04_environmental_GWAS/output/egwas_results.RData",
  egwas_model = "selected",   # "selected" = the model used for each variable in script 04 (lambda closest to 1); or e.g. "model2"
  lfmm_dir    = "results/05_pRDA_FST_LFMM2/results",
  lfmm_sets   = c("full", "Africa", "Asia"),
  vif_csv     = "results/05_pRDA_FST_LFMM2/tables/environmental_variables_VIF.csv",
  vcf         = "data_filtered/finger_millet_filtered.vcf",
  coords_csv  = "data_filtered/sample_coordinates.csv",      # SampleID, Population (genetic cluster)
  subsets     = list(Africa = c("3", "4"), Asia = c("1", "2")),
  chr_map     = setNames(paste0(rep(1:9, each = 2), c("A", "B")), 1:18),
  window_bp   = c(A = 100200, B = 190200),   # r2_VS = 0.2 (script 00.5); windows tile each chromosome
  min_snps    = 3,           # windows with fewer SNPs are not tested
  fdr         = 0.05,
  top_vars    = 6,           # variables shown in the EGWAS WZA figure
  min_n       = 30,          # minimum accessions for an IBD/IBE set
  perms       = 999,
  out_dir     = "results/05.5_WZA_IBD_IBE",
  seed        = 2026, dpi = 600
)

need <- function(p) { m <- p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
                      if (length(m)) install.packages(m, repos = "https://cloud.r-project.org") }
need(c("ggplot2", "dplyr", "data.table", "tidyr"))
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(data.table) })
dir.create(file.path(CFG$out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
tab <- function(f) file.path(CFG$out_dir, f)
msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
save_gg <- function(name, p, w, h) {
  ggsave(file.path(CFG$out_dir, "figures", paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(CFG$out_dir, "figures", paste0(name, ".png")), p, width = w, height = h, dpi = CFG$dpi, bg = "white")
}
lab <- function(v) { v <- sub("wc2\\.[01]_30s_", "", sub("_M_sl1_1km_ll|_M_sd1_1km_ll", "", v)); toupper(sub("^bio_?0?", "BIO", v)) }
set.seed(CFG$seed)

# ---- shared inputs ---------------------------------------------------------------------
e <- new.env(); load(CFG$egwas_rdata, envir = e)
coords <- read.csv(CFG$coords_csv, stringsAsFactors = FALSE)
grp <- setNames(as.character(coords$Population), coords$SampleID)
chr_names <- function(ch) { ch <- as.character(ch); ifelse(ch %in% names(CFG$chr_map), CFG$chr_map[ch], ch) }

# genotypes for allele frequencies (all VCF SNPs, -1/0/1)
read_vcf_dosage <- function(path) {
  L <- readLines(path); L <- L[!startsWith(L, "##")]; h <- strsplit(L[1], "\t")[[1]]
  b <- data.table::fread(text = paste(L[-1], collapse = "\n"), header = FALSE, sep = "\t", colClasses = "character")
  gt <- as.matrix(b[, 10:ncol(b)]); gt <- sub(":.*", "", gt)
  d <- matrix(NA_real_, nrow(gt), ncol(gt)); d[gt %in% c("0/0", "0|0")] <- 0; d[gt %in% c("0/1", "1/0", "0|1", "1|0")] <- 1; d[gt %in% c("1/1", "1|1")] <- 2
  dimnames(d) <- list(b[[3]], h[10:length(h)]); list(D = d, chrom = b[[1]], pos = as.numeric(b[[2]]))
}
V <- read_vcf_dosage(CFG$vcf)
msg("VCF:", nrow(V$D), "SNPs x", ncol(V$D), "accessions")
freq_in <- function(snps, ids) { D <- V$D[snps, intersect(ids, colnames(V$D)), drop = FALSE]; rowMeans(D, na.rm = TRUE) / 2 }

# ==============================================================================
# (A) WZA
# ==============================================================================
make_windows <- function(chr, pos) {           # window id per SNP, tiles of the sub-genome LD distance
  sg <- substring(chr, nchar(chr)); w <- ifelse(sg %in% names(CFG$window_bp), CFG$window_bp[sg], NA)
  ifelse(is.na(w), NA, paste0(chr, ":", floor(pos / w)))
}
wza <- function(d, set, source) {              # d: SNP, chr, pos, variable, p, freq
  d <- d[!is.na(d$p) & !is.na(d$freq) & d$chr %in% CFG$chr_map, ]
  d$p <- pmin(pmax(d$p, 1e-300), 1 - 1e-12); d$z <- qnorm(d$p, lower.tail = FALSE)
  d$w <- d$freq * (1 - d$freq); d$window <- make_windows(d$chr, d$pos); d <- d[!is.na(d$window) & d$w > 0, ]
  dt <- as.data.table(d)[, .(chr = chr[1], start = min(pos), end = max(pos), n_snps = .N, Z_W = sum(w * z) / sqrt(sum(w^2)),
                             top_snp = SNP[which.min(p)], min_p = min(p)), by = .(variable, window)]
  dt <- dt[n_snps >= CFG$min_snps]
  # standardise Z_W for the number of SNPs: mean and SD as quadratic functions of n_snps, per variable
  dt[, c("Z_std", "p_window") := {
    f <- lm(Z_W ~ poly(n_snps, min(2, max(1, uniqueN(n_snps) - 1)), raw = TRUE)); r <- residuals(f)
    s <- lm(abs(r) ~ n_snps); sdv <- pmax(fitted(s) * sqrt(pi / 2), 1e-6); zs <- r / sdv
    list(zs, pnorm(zs, lower.tail = FALSE)) }, by = variable]
  dt[, q_window := p.adjust(p_window, "BH"), by = variable]
  dt[, `:=`(set = set, source = source, significant = q_window <= CFG$fdr, top1pct = Z_std >= quantile(Z_std, 0.99)), by = variable]
  dt[]
}
# --- EGWAS P-values
ga <- as.data.table(e$gwas_analyzed)
sel <- if (CFG$egwas_model == "selected") as.data.table(e$p_lambda)[is_best == TRUE, .(variable, model)] else data.table(variable = unique(ga$variable), model = CFG$egwas_model)
ga <- ga[sel, on = .(variable, model)]
ga[, chr := chr_names(chrom)]
ga[, freq := freq_in(marker, colnames(V$D))[marker]]
res <- list(wza(data.frame(SNP = ga$marker, chr = ga$chr, pos = ga$pos, variable = ga$variable, p = ga$p_value, freq = ga$freq), "full", "EGWAS"))
msg("WZA on EGWAS P-values:", uniqueN(ga$variable), "variables")
# --- LFMM2 P-values
fst <- if (file.exists(file.path(CFG$lfmm_dir, "fst_per_locus_WC.csv"))) fread(file.path(CFG$lfmm_dir, "fst_per_locus_WC.csv"))[, .(SNP, CHROM, POS)] else NULL
for (s in CFG$lfmm_sets) {
  f <- file.path(CFG$lfmm_dir, paste0("lfmm_", s, ".rds")); if (!file.exists(f) || is.null(fst)) { msg("  LFMM2", s, "not found - skipped"); next }
  x <- readRDS(f); pm <- x$pvalues; rownames(pm) <- x$snps
  ids <- if (s == "full") names(grp) else names(grp)[grp %in% CFG$subsets[[s]]]
  fr <- freq_in(x$snps, ids)
  dl <- data.table(SNP = rep(x$snps, ncol(pm)), variable = rep(colnames(pm), each = nrow(pm)), p = as.vector(pm))
  dl <- merge(dl, fst, by = "SNP"); dl[, freq := fr[SNP]]
  res[[length(res) + 1]] <- wza(data.frame(SNP = dl$SNP, chr = dl$CHROM, pos = dl$POS, variable = dl$variable, p = dl$p, freq = dl$freq), s, "LFMM2")
  msg("WZA on LFMM2 P-values:", s, "(", ncol(pm), "variables )")
}
W <- rbindlist(res, fill = TRUE)
fwrite(W, tab("WZA_windows_all.csv"))
sig <- W[significant == TRUE][order(source, set, variable, p_window)]; fwrite(sig, tab("WZA_significant_windows.csv"))
# overlap with single-SNP EGWAS hits (same variable, SNP inside the window)
sm <- as.data.table(e$sig_markers)[, .(variable, chr = chr_names(chrom), pos)]
W[, egwas_hit_in_window := FALSE]
if (nrow(sm)) W[sm, egwas_hit_in_window := TRUE, on = .(variable, chr, start <= pos, end >= pos)]
summ <- W[, .(windows_tested = .N, significant_windows = sum(significant), significant_with_EGWAS_hit = sum(significant & egwas_hit_in_window),
              EGWAS_hit_windows = sum(egwas_hit_in_window), EGWAS_hit_windows_significant_WZA = sum(egwas_hit_in_window & significant)),
          by = .(source, set, variable)][order(source, set, -significant_windows)]
fwrite(summ, tab("WZA_summary_by_variable.csv"))
msg("Significant WZA windows (FDR <=", CFG$fdr, "):", paste(W[, .(n = sum(significant)), by = .(source, set)][, paste0(source, "/", set, "=", n)], collapse = "; "))

# figure: EGWAS WZA for the variables with most significant windows
cum <- W[source == "EGWAS"]; cum[, chr := factor(chr, levels = CFG$chr_map)]; setorder(cum, chr, start)
cum[, idx := seq_len(.N), by = variable]
tv <- summ[source == "EGWAS"][order(-significant_windows, -EGWAS_hit_windows)][seq_len(min(CFG$top_vars, .N)), variable]
d6 <- cum[variable %in% tv]; d6[, vlab := factor(lab(variable), levels = lab(tv))]
brk <- d6[variable == tv[1], .(mid = median(idx)), by = chr]
p <- ggplot(d6, aes(idx, -log10(p_window))) + geom_point(aes(colour = as.integer(chr) %% 2 == 0), size = 0.8) +
  geom_point(data = d6[significant == TRUE], colour = "red", size = 1.6) +
  geom_point(data = d6[egwas_hit_in_window == TRUE], shape = 21, size = 2.6, colour = "black") +
  facet_wrap(~vlab, ncol = 2) + scale_colour_manual(values = c("grey25", "steelblue"), guide = "none") +
  scale_x_continuous(breaks = brk$mid, labels = brk$chr) +
  labs(x = "Chromosome", y = expression(-log[10](italic(P))~"(WZA window)"), title = "Weighted-Z analysis of the environmental GWAS",
       subtitle = sprintf("Windows of %g kb (A) and %g kb (B); red = FDR <= %.2f; circled = window contains a single-SNP EGWAS association",
                          CFG$window_bp["A"] / 1000, CFG$window_bp["B"] / 1000, CFG$fdr)) +
  theme_bw() + theme(axis.text.x = element_text(size = 7))
save_gg("WZA_EGWAS_top_variables", p, 12, 8)
lw <- W[source == "LFMM2", .(Z = max(Z_std), sig = any(significant)), by = .(set, chr, window, start)]
if (nrow(lw)) {
  lw[, chr := factor(chr, levels = CFG$chr_map)]; setorder(lw, set, chr, start); lw[, idx := seq_len(.N), by = set]
  brk <- lw[set == lw$set[1], .(mid = median(idx)), by = chr]
  p <- ggplot(lw, aes(idx, Z)) + geom_point(aes(colour = as.integer(chr) %% 2 == 0), size = 0.7) + geom_point(data = lw[sig == TRUE], colour = "red", size = 1.5) +
    facet_wrap(~set, ncol = 1) + scale_colour_manual(values = c("grey25", "steelblue"), guide = "none") + scale_x_continuous(breaks = brk$mid, labels = brk$chr) +
    labs(x = "Chromosome", y = "Standardised WZA score (maximum over variables)", title = "Weighted-Z analysis of LFMM2 associations") + theme_bw() + theme(axis.text.x = element_text(size = 7))
  save_gg("WZA_LFMM2_sets", p, 11, 8)
}

# ==============================================================================
# (B) ISOLATION BY DISTANCE vs ISOLATION BY ENVIRONMENT
# ==============================================================================
G <- e$geno_mat_final; envd <- e$env_data
ids_all <- intersect(rownames(G), envd$sample_id)
envd <- envd[match(ids_all, envd$sample_id), ]; G <- G[ids_all, ]
ev <- if (file.exists(CFG$vif_csv)) { v <- read.csv(CFG$vif_csv); v$variable[v$kept_after_VIF] } else setdiff(names(envd), c("sample_id", "latitude", "longitude"))
ev <- intersect(ev, names(envd)); msg("IBD/IBE: environmental distance from", length(ev), "variables")
hav <- function(lat, lon) { r <- pi / 180; la <- lat * r; lo <- lon * r; n <- length(la); D <- matrix(0, n, n)
  for (i in seq_len(n)) { a <- sin((la - la[i]) / 2)^2 + cos(la[i]) * cos(la) * sin((lo - lo[i]) / 2)^2; D[i, ] <- 2 * 6371 * asin(pmin(1, sqrt(a))) }
  D }
mmrr <- function(Y, X, perms) {                # Wang (2013): regression on distance matrices, permutation of Y
  lt <- lower.tri(Y); y <- scale(Y[lt]); Xm <- scale(sapply(X, function(M) M[lt]))
  fit <- lm.fit(cbind(1, Xm), y); b <- fit$coefficients[-1]; r2 <- 1 - sum(fit$residuals^2) / sum((y - mean(y))^2)
  tt <- function(f, XX) { rss <- sum(f$residuals^2); df <- length(y) - ncol(XX); se <- sqrt(diag(solve(crossprod(XX))) * rss / df); f$coefficients / se }
  t0 <- tt(fit, cbind(1, Xm))[-1]; F0 <- (r2 / ncol(Xm)) / ((1 - r2) / (length(y) - ncol(Xm) - 1))
  cnt <- numeric(length(b)); cF <- 0
  for (k in seq_len(perms)) { o <- sample(nrow(Y)); yp <- scale(Y[o, o][lt]); fp <- lm.fit(cbind(1, Xm), yp)
    tp <- tt(fp, cbind(1, Xm))[-1]; r2p <- 1 - sum(fp$residuals^2) / sum((yp - mean(yp))^2)
    cnt <- cnt + (abs(tp) >= abs(t0)); cF <- cF + ((r2p / ncol(Xm)) / ((1 - r2p) / (length(y) - ncol(Xm) - 1)) >= F0) }
  data.frame(term = names(X), coefficient = b, t = t0, p = (cnt + 1) / (perms + 1), R2 = r2, model_p = (cF + 1) / (perms + 1))
}
mantel <- function(Y, X, Z = NULL, perms) {    # (partial) Mantel test, Pearson, permuting Y
  lt <- lower.tri(Y); y <- Y[lt]; x <- X[lt]
  pr <- function(a, b, z) if (is.null(z)) cor(a, b) else cor(residuals(lm(a ~ z)), residuals(lm(b ~ z)))
  z <- if (is.null(Z)) NULL else Z[lt]; r0 <- pr(y, x, z)
  rp <- replicate(perms, { o <- sample(nrow(Y)); pr(Y[o, o][lt], x, z) })
  c(r = r0, p = (1 + sum(rp >= r0)) / (perms + 1))
}
sets <- list(`Full panel` = ids_all)
for (s in names(CFG$subsets)) sets[[s]] <- ids_all[which(grp[ids_all] %in% CFG$subsets[[s]])]   # accessions without a cluster are only in the full panel
for (k in sort(unique(na.omit(grp[ids_all])))) sets[[paste("Cluster", k)]] <- ids_all[which(grp[ids_all] == k)]
sets <- sets[vapply(sets, length, 0L) >= CFG$min_n]
mm <- list(); mt <- list(); pts <- NULL
for (s in names(sets)) {
  id <- sets[[s]]; Gs <- G[id, , drop = FALSE]
  Dg <- as.matrix(dist(Gs, method = "manhattan")) / (2 * ncol(Gs))       # allele-sharing distance
  Dx <- hav(envd$latitude[match(id, envd$sample_id)], envd$longitude[match(id, envd$sample_id)])
  Es <- scale(as.matrix(envd[match(id, envd$sample_id), ev])); Es[is.na(Es)] <- 0; De <- as.matrix(dist(Es))
  msg("  ", s, ":", length(id), "accessions,", choose(length(id), 2), "pairs")
  r <- mmrr(Dg, list(geography_km = Dx, environment = De), CFG$perms); r$set <- s; r$n <- length(id); mm[[s]] <- r
  m1 <- mantel(Dg, Dx, perms = CFG$perms); m2 <- mantel(Dg, De, perms = CFG$perms)
  m3 <- mantel(Dg, Dx, De, CFG$perms); m4 <- mantel(Dg, De, Dx, CFG$perms)
  mt[[s]] <- data.frame(set = s, n = length(id), test = c("IBD: genetic ~ geography", "IBE: genetic ~ environment",
                                                         "IBD | environment (partial)", "IBE | geography (partial)"),
                        r = c(m1["r"], m2["r"], m3["r"], m4["r"]), p = c(m1["p"], m2["p"], m3["p"], m4["p"]))
  if (s == "Full panel") { lt <- lower.tri(Dg); gi <- grp[id]; same <- outer(gi, gi, "==")
    pts <- data.frame(genetic = Dg[lt], geography = Dx[lt], environment = De[lt], pair = ifelse(same[lt], "Same cluster", "Different clusters")) }
}
MM <- bind_rows(mm) %>% select(set, n, term, coefficient, t, p, R2, model_p); MT <- bind_rows(mt)
rownames(MM) <- NULL; rownames(MT) <- NULL
write.csv(MM, tab("IBD_IBE_MMRR.csv"), row.names = FALSE); write.csv(MT, tab("IBD_IBE_Mantel.csv"), row.names = FALSE)
print(MM); print(MT)
if (!is.null(pts)) {
  set.seed(1); pp <- pts[sample(nrow(pts), min(nrow(pts), 15000)), ]
  pl <- tidyr::pivot_longer(pp, c(geography, environment), names_to = "predictor", values_to = "distance")
  pl$predictor <- factor(pl$predictor, c("geography", "environment"), c("Geographic distance (km)", "Environmental distance (scaled)"))
  p <- ggplot(pl, aes(distance, genetic, colour = pair)) + geom_point(size = 0.4, alpha = 0.25) + geom_smooth(method = "loess", se = FALSE, linewidth = 0.8) +
    facet_wrap(~predictor, scales = "free_x") + scale_colour_manual(values = c("Same cluster" = "#1b7837", "Different clusters" = "#762a83"), name = NULL) +
    labs(y = "Genetic distance (allele sharing)", x = NULL, title = "Isolation by distance and by environment (full panel)",
         subtitle = with(MM[MM$set == "Full panel", ], sprintf("MMRR: geography b = %.3f (P = %.3f), environment b = %.3f (P = %.3f), R2 = %.3f",
                                                               coefficient[1], p[1], coefficient[2], p[2], R2[1]))) +
    theme_bw() + theme(legend.position = "top")
  save_gg("IBD_IBE_full_panel", p, 10, 5)
}
msg("Done ->", normalizePath(CFG$out_dir))
