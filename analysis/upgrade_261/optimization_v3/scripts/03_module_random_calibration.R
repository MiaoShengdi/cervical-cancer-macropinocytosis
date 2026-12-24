# 03_module_random_calibration.R
# Expression-matched random gene-set calibration of virtual-perturbation modules:
#   (A) scTAM donor-level Treat-vs-Control module score difference
#   (B) TCGA-CESC OS adjusted Cox HR (mean-z-score module, same scoring for null sets)
suppressPackageStartupMessages({
  library(data.table)
  library(Seurat)
  library(Matrix)
  library(survival)
})
set.seed(20261224)
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
res_dir <- file.path(up, "04_downstream_chain", "results")
v2_sc <- file.path(up, "optimization_v2", "02_scTAM_donor", "tables", "scTAM_donor_level_summary.csv")
out_dir <- file.path(up, "optimization_v3", "03_module_calibration")
tab_dir <- file.path(out_dir, "tables"); dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
log_dir <- file.path(up, "optimization_v3", "logs"); dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(log_dir, "03_module_random_calibration.log"), split = TRUE)
cat("=== Module random-set calibration start:", as.character(Sys.time()), "===\n")
B_SC <- 500L
B_TCGA <- 200L

# ---------------- A. scTAM donor-level calibration ----------------
datasets <- list(
  SCC = list(rds = file.path(root, "scRNA_巨噬细胞巨胞饮", "results", "macrophages_SCC.rds"),
             scores = c(SCC_ITGB1 = "scTAM_SCC_ITGB1_module_scores_cells.csv.gz")),
  ADC = list(rds = file.path(root, "scRNA_巨噬细胞巨胞饮", "results", "macrophages_ADC.rds"),
             scores = c(ADC_ARPC1B = "scTAM_ADC_ARPC1B_module_scores_cells.csv.gz",
                        ADC_ACTR2 = "scTAM_ADC_ACTR2_module_scores_cells.csv.gz",
                        ADC_ITGB1 = "scTAM_ADC_ITGB1_module_scores_cells.csv.gz"))
)
v2sc <- fread(v2_sc, data.table = FALSE)

sample_matched_sets <- function(k, module_genes, bg_genes, mu_bg, B, exclude, pool_genes = NULL) {
  # candidate pool for sampling = pool_genes (e.g. mean>0.05), W rows = bg_genes (all sd>0)
  cand <- setdiff(if (is.null(pool_genes)) bg_genes else pool_genes, exclude)
  if (length(cand) < k) stop("Not enough background genes for module size ", k)
  br <- sort(unique(c(-Inf, as.numeric(quantile(mu_bg[cand], probs = seq(0, 1, 0.1), na.rm = TRUE, type = 8)), Inf)))
  if (length(br) < 4) br <- c(-Inf, seq(min(mu_bg[cand]), max(mu_bg[cand]), length.out = 9), Inf)
  bin_all <- cut(mu_bg[cand], breaks = br, include.lowest = TRUE, labels = FALSE)
  mod_in <- intersect(module_genes, bg_genes)
  bin_mod <- cut(mu_bg[mod_in], breaks = br, include.lowest = TRUE, labels = FALSE)
  pool <- split(cand, bin_all)
  need <- as.numeric(table(factor(bin_mod, levels = sort(unique(bin_all)))))
  names(need) <- as.character(sort(unique(bin_all)))
  W <- matrix(0L, nrow = length(bg_genes), ncol = B, dimnames = list(bg_genes, NULL))
  idx_bg <- setNames(seq_along(bg_genes), bg_genes)
  for (b in seq_len(B)) {
    chosen <- character(0)
    for (bn in names(pool)) {
      m <- need[bn]; if (is.na(m) || m <= 0) next
      pj <- setdiff(pool[[bn]], chosen)
      if (length(pj) < m) m <- length(pj)
      chosen <- c(chosen, sample(pj, m))
    }
    if (length(chosen) < k) {
      rem <- setdiff(cand, chosen)
      chosen <- c(chosen, sample(rem, k - length(chosen)))
    }
    W[idx_bg[chosen], b] <- 1L
  }
  Matrix(W, sparse = TRUE)
}

sc_rows <- list()
for (ds in names(datasets)) {
  info <- datasets[[ds]]
  obj <- readRDS(info$rds)
  dat <- GetAssayData(obj, assay = "RNA", layer = "data")
  dat <- as(dat, "dgCMatrix")
  cells <- colnames(obj)
  meta <- obj[[]]
  donor <- sub("_.*$", "", cells)
  type <- as.character(meta$Type)
  keep_cells <- !is.na(type) & type %in% c("Treat", "Control")
  cells <- cells[keep_cells]; donor <- donor[keep_cells]; type <- type[keep_cells]
  dat <- dat[, cells, drop = FALSE]
  cat("\n== scTAM", ds, ": cells", length(cells), "; donors:", paste(names(table(donor)), table(donor), collapse = "; "), "\n")
  mu_all <- Matrix::rowMeans(dat)
  sq_all <- Matrix::rowSums(dat^2)
  sd_all <- sqrt(pmax(0, sq_all - ncol(dat) * mu_all^2) / (ncol(dat) - 1))
  names(sd_all) <- rownames(dat)
  names(mu_all) <- rownames(dat)
  bg_all <- rownames(dat)[is.finite(sd_all) & sd_all > 0 & mu_all > 0]
  mu_all <- mu_all[bg_all]; sd_all <- sd_all[bg_all]
  bg_pool <- bg_all[mu_all > 0.05]
  mat <- as.matrix(dat[bg_all, , drop = FALSE])
  mu <- mu_all; sdb <- sd_all
  cat("  background genes (sd>0):", length(bg_all), "; sampling pool (mean>0.05):", length(bg_pool), "\n")
  Z <- sweep(mat, 1, mu, "-")
  Z <- sweep(Z, 1, sdb, "/")
  rm(mat); gc()
  for (tag in names(info$scores)) {
    sc <- fread(file.path(res_dir, info$scores[[tag]]), data.table = FALSE)
    sc$donor <- sub("_.*$", "", sc$cell)
    # module file: tag format DS_TARGET
    parts <- strsplit(tag, "_", fixed = TRUE)[[1]]
    mod_file <- file.path(res_dir, paste0("modules_", tag, ".csv"))
    if (!file.exists(mod_file)) { cat("  missing module file:", mod_file, "\n"); next }
    mf <- fread(mod_file, data.table = FALSE)
    for (mod in unique(mf$module)) {
      genes <- intersect(mf$gene[mf$module == mod], bg_all)
      genes_avail <- intersect(mf$gene[mf$module == mod], rownames(dat))
      # observed score from v1/v2 cell score file (matches v2 donor summary)
      if (!mod %in% colnames(sc)) next
      obs_cell <- sc[[mod]]
      okc <- is.finite(obs_cell) & !is.na(sc$Type) & sc$Type %in% c("Treat", "Control")
      obs_df <- data.frame(score = obs_cell[okc], donor = sc$donor[okc], Type = sc$Type[okc])
      d_obs <- aggregate(score ~ donor + Type, data = obs_df, FUN = mean)
      tr <- d_obs$score[d_obs$Type == "Treat"]; ct <- d_obs$score[d_obs$Type == "Control"]
      obs_diff <- mean(tr) - mean(ct)
      wt_p <- t.test(tr, ct)$p.value
      obs_direct <- colMeans(Z[genes, , drop = FALSE])
      dm_o <- tapply(obs_direct, donor, mean)
      tr_o <- names(dm_o)[grepl("^Treat", names(dm_o))]; ct_o <- names(dm_o)[grepl("^Control", names(dm_o))]
      obs_direct_diff <- mean(dm_o[tr_o]) - mean(dm_o[ct_o])
      cat(sprintf("  %s %s: module genes %d (in bg %d); observed donor diff %.4f (direct %.4f, Welch P=%.3g); sampling %d sets...\n",
                  tag, mod, length(genes_avail), length(genes), obs_diff, obs_direct_diff, wt_p, B_SC))
      if (length(genes) < 3) { cat("   too few genes, skip\n"); next }
      exclude <- unique(c(genes_avail, parts[2]))
      W <- sample_matched_sets(length(genes), genes, bg_all, mu, B_SC, exclude = exclude, pool_genes = bg_pool)
      S <- as.matrix(Matrix::crossprod(W, Z)) / length(genes)  # mean z-score per cell, same scale as module
      # donor means for each random set
      dm <- rowsum(t(S), group = donor)
      dn <- as.numeric(table(donor)[rownames(dm)])
      dm <- dm / dn
      tr_d <- rownames(dm)[grepl("^Treat", rownames(dm))]
      ct_d <- rownames(dm)[grepl("^Control", rownames(dm))]
      # if donor prefix is not Treat/Control, fall back using cell Type per donor
      if (length(tr_d) == 0 || length(ct_d) == 0) {
        d2t <- tapply(type, donor, function(x) names(sort(table(x), decreasing = TRUE))[1])
        tr_d <- names(d2t)[d2t == "Treat"]; ct_d <- names(d2t)[d2t == "Control"]
      }
      null_diff <- colMeans(dm[tr_d, , drop = FALSE]) - colMeans(dm[ct_d, , drop = FALSE])
      p_abs <- (sum(abs(null_diff) >= abs(obs_diff) - 1e-12) + 1) / (B_SC + 1)
      if (obs_diff >= 0) p_dir <- (sum(null_diff >= obs_diff - 1e-12) + 1) / (B_SC + 1) else p_dir <- (sum(null_diff <= obs_diff + 1e-12) + 1) / (B_SC + 1)
      zcal <- (obs_diff - mean(null_diff)) / sd(null_diff)
      sc_rows[[paste(tag, mod)]] <- data.frame(
        dataset_target = tag, subtype = ds, module = mod, n_genes_module = length(genes_avail),
        n_genes_in_bg = length(genes), n_random_sets = B_SC,
        observed_donor_diff = obs_diff, observed_donor_diff_direct_from_Z = obs_direct_diff, observed_welch_P = wt_p,
        null_mean_diff = mean(null_diff), null_sd_diff = sd(null_diff),
        null_q025 = as.numeric(quantile(null_diff, 0.025)), null_q975 = as.numeric(quantile(null_diff, 0.975)),
        calibration_z = zcal, empirical_P_abs = p_abs, empirical_P_direction = p_dir,
        n_null_abs_ge_obs = sum(abs(null_diff) >= abs(obs_diff) - 1e-12),
        stringsAsFactors = FALSE
      )
      rm(W, S, dm); gc()
    }
  }
  rm(obj, dat, Z); gc()
}
sc_cal <- do.call(rbind, sc_rows); rownames(sc_cal) <- NULL
fwrite(sc_cal, file.path(tab_dir, "scTAM_random_set_calibration.csv"))
cat("\nscTAM calibration summary:\n"); print(sc_cal)

# ---------------- B. TCGA OS Cox calibration ----------------
ex <- readRDS(file.path(up, "04_downstream_chain", "data", "TCGA_CESC_expr_log2.rds"))
clin <- as.data.frame(readRDS(file.path(up, "04_downstream_chain", "data", "TCGA_CESC_clinical.rds")))
targets <- list(
  list(ds = "SCC", h = "Squamous", target = "ITGB1", tag = "SCC_ITGB1"),
  list(ds = "ADC", h = "Adeno", target = "ARPC1B", tag = "ADC_ARPC1B"),
  list(ds = "ADC", h = "Adeno", target = "ACTR2", tag = "ADC_ACTR2"),
  list(ds = "ADC", h = "Adeno", target = "ITGB1", tag = "ADC_ITGB1")
)
tc_rows <- list()
fit_hr <- function(dd, score) {
  dd$z <- as.numeric(scale(score))
  f <- tryCatch(coxph(Surv(OS_time, OS_event) ~ z + AGE + stage_advanced + grade_high, data = dd), error = function(e) NULL)
  if (is.null(f)) return(c(HR = NA, P = NA, logHR = NA))
  s <- summary(f)$coefficients["z", ]; ci <- summary(f)$conf.int["z", ]
  c(HR = as.numeric(s["exp(coef)"]), P = as.numeric(s["Pr(>|z|)"]), logHR = as.numeric(s["coef"]))
}
for (tg in targets) {
  mod_file <- file.path(res_dir, paste0("modules_", tg$tag, ".csv"))
  if (!file.exists(mod_file)) next
  mf <- fread(mod_file, data.table = FALSE)
  cl <- clin[clin$histology == tg$h, , drop = FALSE]
  sam <- intersect(cl$sampleId, colnames(ex))
  cl <- cl[match(sam, cl$sampleId), , drop = FALSE]
  dd <- data.frame(sampleId = sam, AGE = as.numeric(cl$AGE),
                   stage_advanced = factor(cl$stage_advanced, levels = c("I-II", "III-IV")),
                   grade_high = factor(cl$grade_high, levels = c("G1-2", "G3-4")),
                   OS_time = as.numeric(cl$OS_time), OS_event = as.numeric(cl$OS_event))
  dd <- dd[complete.cases(dd) & dd$OS_time > 0 & dd$OS_event %in% c(0, 1), , drop = FALSE]
  sub_ex <- ex[, dd$sampleId, drop = FALSE]
  # background genes with sd>0 and mean>0.1 in complete-case subtype samples
  mu_ex <- rowMeans(sub_ex); sd_ex <- sqrt(rowSums((sub_ex - mu_ex)^2) / (ncol(sub_ex) - 1))
  bg <- rownames(sub_ex)[is.finite(sd_ex) & sd_ex > 0 & mu_ex > 0.1]
  mat <- as.matrix(sub_ex[bg, , drop = FALSE]); mu <- mu_ex[bg]; sdb <- sd_ex[bg]
  Z <- sweep(mat, 1, mu, "-"); Z <- sweep(Z, 1, sdb, "/")
  cat("\n== TCGA", tg$tag, "OS complete-case n=", nrow(dd), "events=", sum(dd$OS_event), "bg=", length(bg), "\n")
  for (mod in unique(mf$module)) {
    genes_all <- mf$gene[mf$module == mod]
    genes <- intersect(genes_all, bg)
    if (length(genes) < 3) next
    obs_score <- colMeans(Z[genes, , drop = FALSE])
    obs <- fit_hr(dd, obs_score)
    # random sets: decile-matched on mean expression among bg excluding module & target
    cand <- setdiff(bg, unique(c(genes, tg$target)))
    br <- unique(quantile(mu[cand], probs = seq(0, 1, 0.1), na.rm = TRUE, type = 8))
    bin_all <- cut(mu[cand], breaks = br, include.lowest = TRUE, labels = FALSE)
    mod_in <- intersect(genes, cand)
    pool <- split(cand, bin_all)
    need <- as.numeric(table(factor(cut(mu[mod_in], breaks = br, include.lowest = TRUE, labels = FALSE), levels = sort(unique(bin_all)))))
    names(need) <- as.character(sort(unique(bin_all)))
    null_hr <- numeric(B_TCGA); null_p <- numeric(B_TCGA); null_loghr <- numeric(B_TCGA); okn <- logical(B_TCGA)
    for (b in seq_len(B_TCGA)) {
      chosen <- character(0)
      for (bn in names(pool)) {
        m <- need[bn]; if (is.na(m) || m <= 0) next
        pj <- setdiff(pool[[bn]], chosen)
        if (length(pj) < m) m <- length(pj)
        chosen <- c(chosen, sample(pj, m))
      }
      if (length(chosen) < length(genes)) chosen <- c(chosen, sample(setdiff(cand, chosen), length(genes) - length(chosen)))
      sc_b <- colMeans(Z[chosen, , drop = FALSE])
      rr <- fit_hr(dd, sc_b)
      null_hr[b] <- rr["HR"]; null_p[b] <- rr["P"]; null_loghr[b] <- rr["logHR"]; okn[b] <- is.finite(rr["logHR"])
    }
    v <- null_loghr[okn]; obs_l <- obs["logHR"]
    p_abs <- (sum(abs(v) >= abs(obs_l) - 1e-12) + 1) / (sum(okn) + 1)
    if (obs_l >= 0) p_dir <- (sum(v >= obs_l - 1e-12) + 1) / (sum(okn) + 1) else p_dir <- (sum(v <= obs_l + 1e-12) + 1) / (sum(okn) + 1)
    tc_rows[[paste(tg$tag, mod)]] <- data.frame(
      subtype = tg$ds, target = tg$target, module = mod, endpoint = "OS",
      n = nrow(dd), events = sum(dd$OS_event), n_genes_module = length(genes), n_random_sets = sum(okn),
      observed_HR_meanZ = obs["HR"], observed_P_meanZ = obs["P"],
      null_median_HR = median(null_hr[okn], na.rm = TRUE),
      null_HR_q025 = as.numeric(quantile(null_hr[okn], 0.025, na.rm = TRUE)),
      null_HR_q975 = as.numeric(quantile(null_hr[okn], 0.975, na.rm = TRUE)),
      empirical_P_abs = p_abs, empirical_P_direction = p_dir,
      stringsAsFactors = FALSE
    )
    cat(sprintf("  %s: genes %d; obs HR=%.3f P=%.3g; null median HR=%.3f; empirical P_abs=%.3g P_dir=%.3g\n",
                mod, length(genes), obs["HR"], obs["P"], median(null_hr[okn], na.rm = TRUE), p_abs, p_dir))
  }
  rm(Z, mat); gc()
}
tc_cal <- do.call(rbind, tc_rows); rownames(tc_cal) <- NULL
fwrite(tc_cal, file.path(tab_dir, "tcga_module_random_calibration.csv"))
cat("\nTCGA calibration summary:\n"); print(tc_cal)
cat("=== Done:", as.character(Sys.time()), "===\n")
sink()