################################################################################
# 04.5_BSLMM_power.R  -  CENTROID-FILTERED PIPELINE (run after 04)
#
# Effect-size basis for statements about genetic architecture.
#  (A) Bayesian sparse linear mixed model (BSLMM; Zhou et al., 2013) for key variables:
#      PVE   = proportion of variance explained by all SNPs
#      PGE   = proportion of PVE due to sparse, larger-effect SNPs
#      n_gamma = number of larger-effect SNPs
#      Uses GEMMA if it is installed (recommended); otherwise BGLR BayesC as a fallback,
#      which gives PVE and the number of non-zero effects but no PGE.
#  (B) Power simulation on the observed genotypes and kinship: a single locus of known
#      PVE (and MAF class) is added to a polygenic background and tested with the same
#      mixed model (K + 3 PCs, P3D) and FDR as the EGWAS. Power = proportion of
#      replicates in which a significant marker lies within the LD window of the locus.
#
# Inputs : results/04_environmental_GWAS/output/egwas_results.RData
# Outputs: results/04.5_BSLMM_power/ (tables + figures)
################################################################################

CFG <- list(
  egwas_rdata = "results/04_environmental_GWAS/output/egwas_results.RData",
  out_dir     = "results/04.5_BSLMM_power",
  # ---- (A) BSLMM ----
  bslmm_vars  = c("bio_13", "bio_18", "bio_16", "bio_14", "bio_12", "bio_05", "PHIHOX_M_sl1_1km_ll", "CECSOL_M_sl1_1km_ll"),
  residualize_pcs = 3,             # regress each variable on this many genetic PCs first (matches the EGWAS K + 3 PCs); 0 = none
  gemma = "/opt/anaconda3/envs/gemma/bin/gemma",           # path to the GEMMA binary (conda install -c bioconda gemma); "" = skip GEMMA
  gemma_burn  = 100000, gemma_samp = 1000000,
  bglr_iter   = 12000,  bglr_burn  = 2000,     # fallback
  # ---- (B) power simulation ----
  pve_grid    = c(0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30),
  maf_bins    = list(`0.05-0.10` = c(0.05, 0.10), `0.10-0.25` = c(0.10, 0.25), `0.25-0.50` = c(0.25, 0.50)),
  h2_background = 0.40,            # polygenic (kinship) share of variance in the simulated variable
  n_rep       = 30,                # replicates per PVE x MAF class
  n_pcs       = 3,
  fdr         = 0.20,              # same as the EGWAS
  ld_window   = c(A = 100200, B = 190200, genome = 121200),   # r2_VS = 0.2, filtered panel (script 00.5)
  seed        = 2026, dpi = 600
)

need <- function(p) { m <- p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
if (length(m)) install.packages(m, repos = "https://cloud.r-project.org") }
need(c("rrBLUP", "ggplot2", "dplyr", "BGLR"))
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
dir.create(file.path(CFG$out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
tab <- function(f) file.path(CFG$out_dir, f)
msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
save_gg <- function(name, p, w, h) {
  ggsave(file.path(CFG$out_dir, "figures", paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(CFG$out_dir, "figures", paste0(name, ".png")), p, width = w, height = h, dpi = CFG$dpi, bg = "white")
}
set.seed(CFG$seed)

e <- new.env(); load(CFG$egwas_rdata, envir = e)
G <- e$geno_mat_final; K <- e$K; info <- e$snp_info_final; env <- e$env_data
n <- nrow(G); m <- ncol(G)
eK <- eigen(K, symmetric = TRUE); PCs <- eK$vectors[, seq_len(max(CFG$n_pcs, CFG$residualize_pcs)), drop = FALSE]
msg("Genotypes:", n, "accessions x", m, "SNPs")

# ==============================================================================
# (A) BSLMM
# ==============================================================================
gemma_ok <- nzchar(CFG$gemma) && nzchar(Sys.which(CFG$gemma))
msg("BSLMM engine:", if (gemma_ok) "GEMMA" else "BGLR BayesC (GEMMA not found)")
prep_y <- function(v) {
  y <- env[[v]][match(rownames(G), env$sample_id)]; y[is.na(y)] <- median(y, na.rm = TRUE)
  if (CFG$residualize_pcs > 0) y <- residuals(lm(y ~ PCs[, seq_len(CFG$residualize_pcs)]))
  as.numeric(scale(y))
}
q3 <- function(x) { x <- suppressWarnings(as.numeric(x)); x <- x[is.finite(x)]
if (!length(x)) NA_character_ else sprintf("%.3f (%.3f-%.3f)", median(x), quantile(x, 0.025), quantile(x, 0.975)) }
# GEMMA output files: tab-separated with a trailing tab on data rows (and spaces in some headers); read
# them independently of that layout, so the columns are never shifted
GEMMA_COLS <- list(hyp = c("h", "pve", "rho", "pge", "pi", "n_gamma"), param = c("chr", "rs", "ps", "n_miss", "alpha", "beta", "gamma"))
read_gemma <- function(f) {
  L <- readLines(f, warn = FALSE); L <- L[nzchar(trimws(L))]; if (length(L) < 1) return(NULL)
  first <- strsplit(trimws(L[1]), "[[:space:]]+")[[1]]
  type <- if (grepl("\\.hyp\\.txt$", f)) "hyp" else if (grepl("\\.param\\.txt$", f)) "param" else NA
  # some GEMMA builds (e.g. macOS) write no header line: if the first line is numeric, use GEMMA's standard column names
  headerless <- !is.na(type) && !any(first %in% GEMMA_COLS[[type]])
  if (headerless) { hdr <- GEMMA_COLS[[type]]; body <- L } else { hdr <- first; body <- L[-1] }
  if (!length(body)) return(NULL)
  rows <- strsplit(trimws(body), "[[:space:]]+")
  m <- do.call(rbind, lapply(rows, function(r) { length(r) <- length(hdr); r }))
  d <- as.data.frame(m, stringsAsFactors = FALSE); names(d) <- hdr
  for (cc in setdiff(hdr, "rs")) d[[cc]] <- suppressWarnings(as.numeric(d[[cc]]))
  d
}
bslmm <- list(); vars <- intersect(CFG$bslmm_vars, names(env))
if (gemma_ok) {
  gd <- file.path(CFG$out_dir, "gemma"); dir.create(gd, showWarnings = FALSE)
  gfile <- file.path(gd, "geno.bimbam.txt")
  write.table(data.frame(info$marker, "A", "C", t(G + 1)), gfile, sep = ",", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
for (v in vars) {
  y <- prep_y(v); msg("  BSLMM:", v)
  if (gemma_ok) {
    pf <- file.path(gd, paste0(v, ".pheno.txt")); write.table(y, pf, quote = FALSE, row.names = FALSE, col.names = FALSE)
    st <- system2(CFG$gemma, c("-g", gfile, "-p", pf, "-bslmm", "1", "-w", CFG$gemma_burn, "-s", CFG$gemma_samp,
                               "-seed", CFG$seed, "-outdir", gd, "-o", v), stdout = TRUE, stderr = TRUE)
    hf <- file.path(gd, paste0(v, ".hyp.txt")); pf2 <- file.path(gd, paste0(v, ".param.txt")); lf <- file.path(gd, paste0(v, ".log.txt"))
    log_tail <- function() if (file.exists(lf)) paste(tail(readLines(lf, warn = FALSE), 4), collapse = " | ") else paste(tail(st, 4), collapse = " | ")
    if (!file.exists(hf)) { msg("    GEMMA wrote no hyp file for", v, "- GEMMA output:", log_tail()); next }
    h <- read_gemma(hf); pp <- if (file.exists(pf2)) read_gemma(pf2) else NULL
    need_h <- c("pve", "pge", "n_gamma")
    if (is.null(h) || !nrow(h) || !all(need_h %in% names(h))) {
      msg("    GEMMA hyp file for", v, "is incomplete (columns:", paste(names(h), collapse = ", "), "; rows:", if (is.null(h)) 0 else nrow(h), ") - GEMMA log:", log_tail()); next }
    has_pp <- !is.null(pp) && nrow(pp) > 0 && all(c("rs", "gamma") %in% names(pp)) && any(!is.na(pp$gamma))
    if (!has_pp) msg("    note: GEMMA param file for", v, "missing or incomplete - SNP inclusion probabilities not reported")
    bslmm[[v]] <- data.frame(variable = v, engine = "GEMMA BSLMM", PVE = q3(h$pve), PGE = q3(h$pge), n_gamma = q3(h$n_gamma),
                             PVE_median = median(h$pve), PGE_median = median(h$pge), n_gamma_median = median(h$n_gamma),
                             n_SNPs_PIP_above_0.1 = if (has_pp) sum(pp$gamma > 0.1, na.rm = TRUE) else NA,
                             top_SNP = if (has_pp) as.character(pp$rs[which.max(pp$gamma)]) else NA,
                             top_PIP = if (has_pp) max(pp$gamma, na.rm = TRUE) else NA)
  } else {
    X <- scale(G); X[is.na(X)] <- 0
    pre <- file.path(tempdir(), paste0("bglr_", v, "_"))
    fit <- BGLR::BGLR(y = y, ETA = list(list(X = X, model = "BayesC", saveEffects = FALSE)), nIter = CFG$bglr_iter,
                      burnIn = CFG$bglr_burn, saveAt = pre, verbose = FALSE)
    par <- read.table(paste0(pre, "ETA_1_parBayesC.dat"), header = TRUE); ve <- scan(paste0(pre, "varE.dat"), quiet = TRUE)
    keep <- seq_len(nrow(par)) > nrow(par) * CFG$bglr_burn / CFG$bglr_iter
    g <- m * par$probIn[keep] * par$varB[keep]; pve <- g / (g + ve[keep]); ng <- m * par$probIn[keep]
    bslmm[[v]] <- data.frame(variable = v, engine = "BGLR BayesC (fallback)", PVE = q3(pve), PGE = NA, n_gamma = q3(ng),
                             PVE_median = median(pve), PGE_median = NA, n_gamma_median = median(ng),
                             n_SNPs_PIP_above_0.1 = sum(fit$ETA[[1]]$d > 0.1), top_SNP = info$marker[which.max(fit$ETA[[1]]$d)],
                             top_PIP = max(fit$ETA[[1]]$d))
  }
}
bs <- bind_rows(bslmm)
if (!nrow(bs)) msg("No BSLMM results - see the messages above for each variable") else {
  write.csv(bs, tab("BSLMM_summary.csv"), row.names = FALSE); print(bs[, c("variable", "engine", "PVE", "PGE", "n_gamma")]) }
if (nrow(bs)) {
  p <- ggplot(bs, aes(reorder(variable, PVE_median), PVE_median)) + geom_col(fill = "steelblue") + coord_flip() +
    labs(x = NULL, y = "PVE (posterior median)", title = "Variance in environment of origin explained by all SNPs",
         subtitle = paste0(bs$engine[1], if (CFG$residualize_pcs) paste0("; variables adjusted for ", CFG$residualize_pcs, " genetic PCs") else "")) + theme_bw()
  save_gg("BSLMM_PVE", p, 7, 4.5)
}

# ==============================================================================
# (B) POWER SIMULATION
# ==============================================================================
msg("Power simulation:", length(CFG$pve_grid), "PVE values x", length(CFG$maf_bins), "MAF classes x", CFG$n_rep, "replicates")
X0 <- cbind(1, PCs[, seq_len(CFG$n_pcs)])
maf <- { p <- (colMeans(G) + 1) / 2; pmin(p, 1 - p) }
sg  <- function(ch) { k <- suppressWarnings(as.integer(ch)); ifelse(is.na(k) | k > 18, "genome", ifelse(k %% 2 == 1, "A", "B")) }
win <- unname(CFG$ld_window[sg(info$chrom)])
Lk <- eK$vectors %*% diag(sqrt(pmax(eK$values, 0)))           # K = Lk Lk'
scan_p <- function(y) {                                        # P3D mixed-model scan (K + PCs), vectorised over SNPs
  vc <- rrBLUP::mixed.solve(y, X = X0, K = K)
  w <- 1 / sqrt(vc$Vu * pmax(eK$values, 0) + vc$Ve); R <- t(eK$vectors) * w
  ys <- R %*% y; Xs <- R %*% X0; Gs <- R %*% G
  Q <- qr(Xs); ey <- qr.resid(Q, ys); EG <- qr.resid(Q, Gs)
  ss <- colSums(EG^2); b <- drop(crossprod(EG, ey)) / ss; df <- n - ncol(X0) - 1
  rss <- sum(ey^2) - b^2 * ss; t <- b / sqrt(pmax(rss, 1e-12) / df / ss)
  2 * pt(-abs(t), df)
}
qv <- function(p) if (requireNamespace("qvalue", quietly = TRUE)) tryCatch(qvalue::qvalue(p)$qvalues, error = function(e) p.adjust(p, "BH")) else p.adjust(p, "BH")
sim <- list(); k <- 0
for (bn in names(CFG$maf_bins)) {
  pool <- which(maf > CFG$maf_bins[[bn]][1] & maf <= CFG$maf_bins[[bn]][2])
  for (pve in CFG$pve_grid) for (r in seq_len(CFG$n_rep)) {
    j <- pool[sample.int(length(pool), 1)]; x <- as.numeric(scale(G[, j]))
    u <- drop(Lk %*% rnorm(n)); u <- as.numeric(scale(u))
    e_ <- rnorm(n)
    y <- sqrt(pve) * x + sqrt(CFG$h2_background) * u + sqrt(max(1 - pve - CFG$h2_background, 0.01)) * e_
    q <- qv(scan_p(y)); sig <- which(q <= CFG$fdr)
    same <- info$chrom[sig] == info$chrom[j]; near <- sig[same & abs(info$pos[sig] - info$pos[j]) <= win[j]]
    k <- k + 1
    sim[[k]] <- data.frame(maf_class = bn, PVE = pve, rep = r, qtl = info$marker[j], qtl_maf = maf[j],
                           detected = length(near) > 0, n_sig = length(sig), n_linked = sum(same) - length(near),
                           n_false = sum(!same))   # linked = same chromosome beyond the LD window (long-range LD); false = other chromosomes
  }
  msg("  MAF", bn, "done")
}
# null scenario: no locus, polygenic background only -> genomic inflation and false-positive rate
nul <- t(replicate(CFG$n_rep, { u <- as.numeric(scale(drop(Lk %*% rnorm(n))))
p <- scan_p(sqrt(CFG$h2_background) * u + sqrt(1 - CFG$h2_background) * rnorm(n))
c(lambda = median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1), n_sig = sum(qv(p) <= CFG$fdr), prop_p_below_0.001 = mean(p < 0.001)) }))
null_sum <- data.frame(measure = c("Median genomic inflation (lambda)", "Mean significant SNPs per null replicate", "Proportion of P < 0.001 (expected 0.001)",
                                   "Replicates with any significant SNP"),
                       value = round(c(median(nul[, "lambda"]), mean(nul[, "n_sig"]), mean(nul[, "prop_p_below_0.001"]), mean(nul[, "n_sig"] > 0)), 4))
write.csv(null_sum, tab("power_null_calibration.csv"), row.names = FALSE); print(null_sum)
sim <- bind_rows(sim); write.csv(sim, tab("power_simulation_replicates.csv"), row.names = FALSE)
pw <- sim %>% group_by(maf_class, PVE) %>%
  dplyr::summarise(power = mean(detected), power_lo = binom.test(sum(detected), n())$conf.int[1], power_hi = binom.test(sum(detected), n())$conf.int[2],
                   mean_linked_hits = mean(n_linked), mean_false_positives = mean(n_false), empirical_FDR = sum(n_false) / max(1, sum(n_sig)), .groups = "drop")
write.csv(pw, tab("power_by_PVE_and_MAF.csv"), row.names = FALSE)
thr <- pw %>% group_by(maf_class) %>% dplyr::summarise(min_PVE_for_80pct_power = if (any(power >= 0.8)) min(PVE[power >= 0.8]) else NA, .groups = "drop")
write.csv(thr, tab("detectable_effect_size.csv"), row.names = FALSE); print(as.data.frame(pw)); print(as.data.frame(thr))
obs <- if (!is.null(e$sig_markers) && "PVE_percent" %in% names(e$sig_markers)) e$sig_markers$PVE_percent / 100 else numeric(0)
p <- ggplot(pw, aes(PVE * 100, power, colour = maf_class)) + geom_hline(yintercept = 0.8, linetype = 2, colour = "grey50") +
  geom_ribbon(aes(ymin = power_lo, ymax = power_hi, fill = maf_class), alpha = 0.12, colour = NA) + geom_line() + geom_point() +
  { if (length(obs)) geom_rug(data = data.frame(o = obs * 100), aes(x = o), inherit.aes = FALSE, alpha = 0.3, sides = "b") } +
  labs(x = "Variance explained by the simulated locus (%)", y = "Power", colour = "MAF", fill = "MAF",
       title = "Power of the environmental GWAS on the observed genotypes",
       subtitle = sprintf("K + %d PCs, FDR <= %.2f, polygenic background h2 = %.2f, %d replicates per point; rug = single-marker PVE of observed associations",
                          CFG$n_pcs, CFG$fdr, CFG$h2_background, CFG$n_rep)) + theme_bw()
save_gg("power_curve", p, 8, 5.5)
msg("Done ->", normalizePath(CFG$out_dir))
