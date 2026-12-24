# Donor-level pseudobulk / mixed-model re-analysis of scTAM module scores
suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
res_dir <- file.path(up, "04_downstream_chain", "results")
out_dir <- file.path(up, "optimization_v2", "02_scTAM_donor")
tab_dir <- file.path(out_dir, "tables"); dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

files <- c(
  SCC_ITGB1 = "scTAM_SCC_ITGB1_module_scores_cells.csv.gz",
  ADC_ARPC1B = "scTAM_ADC_ARPC1B_module_scores_cells.csv.gz",
  ADC_ACTR2 = "scTAM_ADC_ACTR2_module_scores_cells.csv.gz",
  ADC_ITGB1 = "scTAM_ADC_ITGB1_module_scores_cells.csv.gz"
)
summary_rows <- list()
donor_rows <- list()
for (nm in names(files)) {
  d <- fread(file.path(res_dir, files[[nm]]), data.table = FALSE)
  d$donor <- sub("_.*$", "", d$cell)
  mods <- grep("^module_", colnames(d), value = TRUE)
  for (mod in mods) {
    dd <- d[is.finite(d[[mod]]) & !is.na(d$Type) & !is.na(d$donor), c("cell", "Type", "donor", mod)]
    colnames(dd)[4] <- "score"
    # donor means
    dm <- aggregate(score ~ Type + donor, data = dd, FUN = mean)
    dm$n_cells <- as.numeric(table(dd$donor)[dm$donor])
    dm$subtype_target <- nm; dm$module <- mod
    donor_rows[[paste(nm, mod, nrow(donor_rows))]] <- dm
    tr <- dm$score[dm$Type == "Treat"]; ct <- dm$score[dm$Type == "Control"]
    # Welch t on donor means
    wt <- t.test(tr, ct, var.equal = FALSE)
    # exact Wilcoxon on donor means (small n)
    wx <- tryCatch(wilcox.test(tr, ct, exact = TRUE), error = function(e) list(p.value = NA))
    # exact permutation of donor labels (all combinations)
    allv <- c(tr, ct); n1 <- length(tr); n <- length(allv)
    comb <- combn(n, n1)
    stats <- apply(comb, 2, function(ii) mean(allv[ii]) - mean(allv[-ii]))
    obs <- mean(tr) - mean(ct)
    pperm <- mean(abs(stats) >= abs(obs) - 1e-12)
    # cell-level Wilcoxon (original, for comparison)
    wc <- suppressWarnings(wilcox.test(dd$score[dd$Type == "Treat"], dd$score[dd$Type == "Control"]))
    # linear mixed model: score ~ Type + (1|donor), ML for LRT
    dd$Type <- factor(dd$Type, levels = c("Control", "Treat"))
    fit <- tryCatch(lmer(score ~ Type + (1 | donor), data = dd, REML = FALSE), error = function(e) NULL)
    fit0 <- tryCatch(lmer(score ~ 1 + (1 | donor), data = dd, REML = FALSE), error = function(e) NULL)
    beta <- NA; se <- NA; tval <- NA; lrt_p <- NA; singular <- NA
    if (!is.null(fit)) {
      cf <- summary(fit)$coefficients
      if ("TypeTreat" %in% rownames(cf)) {
        beta <- cf["TypeTreat", "Estimate"]; se <- cf["TypeTreat", "Std. Error"]; tval <- cf["TypeTreat", "t value"]
      }
      singular <- isSingular(fit, tol = 1e-4)
      if (!is.null(fit0)) {
        an <- tryCatch(anova(fit0, fit), error = function(e) NULL)
        if (!is.null(an)) lrt_p <- an$`Pr(>Chisq)`[2]
      }
    }
    summary_rows[[paste(nm, mod)]] <- data.frame(
      dataset_target = nm, module = mod,
      n_cells = nrow(dd), n_donors_Treat = length(tr), n_donors_Control = length(ct),
      donor_mean_Treat = mean(tr), donor_sd_Treat = sd(tr),
      donor_mean_Control = mean(ct), donor_sd_Control = sd(ct),
      donor_diff = obs,
      welch_t_P = wt$p.value, welch_CI_low = wt$conf.int[1], welch_CI_high = wt$conf.int[2],
      wilcox_donor_P = wx$p.value, exact_permutation_P = pperm,
      cell_level_wilcox_P = wc$p.value,
      lmm_beta_Treat_vs_Control = beta, lmm_SE = se, lmm_t = tval,
      lmm_LRT_P = lrt_p, lmm_singular = singular
    )
  }
}
summ <- do.call(rbind, summary_rows)
rownames(summ) <- NULL
fwrite(summ, file.path(tab_dir, "scTAM_donor_level_summary.csv"))
dm_all <- do.call(rbind, donor_rows); rownames(dm_all) <- NULL
fwrite(dm_all, file.path(tab_dir, "scTAM_donor_means.csv"))
print(summ[, c("dataset_target", "module", "n_cells", "n_donors_Treat", "n_donors_Control",
               "donor_diff", "welch_t_P", "wilcox_donor_P", "exact_permutation_P",
               "cell_level_wilcox_P", "lmm_beta_Treat_vs_Control", "lmm_LRT_P", "lmm_singular")])
cat("Saved:", file.path(tab_dir, "scTAM_donor_level_summary.csv"), "\n")