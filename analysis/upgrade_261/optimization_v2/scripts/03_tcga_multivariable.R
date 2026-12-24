# Multivariable Cox, PH diagnostics, C-index and time-dependent AUC for TCGA-CESC
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(timeROC)
})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
ddir <- file.path(up, "04_downstream_chain", "data")
rres <- file.path(up, "04_downstream_chain", "results")
out_dir <- file.path(up, "optimization_v2", "03_tcga_multivariable")
tab_dir <- file.path(out_dir, "tables"); dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

ex <- readRDS(file.path(ddir, "TCGA_CESC_expr_log2.rds"))
clin <- readRDS(file.path(ddir, "TCGA_CESC_clinical.rds"))
clin <- as.data.frame(clin)
cat("clinical rows:", nrow(clin), "cols:", ncol(clin), "\n")

targets <- list(
  list(ds = "SCC", h = "Squamous", target = "ITGB1", tag = "SCC_ITGB1"),
  list(ds = "ADC", h = "Adeno", target = "ARPC1B", tag = "ADC_ARPC1B"),
  list(ds = "ADC", h = "Adeno", target = "ACTR2", tag = "ADC_ACTR2"),
  list(ds = "ADC", h = "Adeno", target = "ITGB1", tag = "ADC_ITGB1")
)
endpoints <- list(OS = c("OS_time", "OS_event"), PFS = c("PFS_time", "PFS_event"), DSS = c("DSS_time", "DSS_event"))

get_auc <- function(time, event, marker) {
  out <- c("12" = NA_real_, "24" = NA_real_, "36" = NA_real_)
  for (tt in c(12, 24, 36)) {
    if (sum(event == 1 & time <= tt) < 2 || sum(time > tt) < 5) next
    r <- tryCatch(timeROC::timeROC(T = time, delta = event, marker = marker, cause = 1,
                                  times = c(tt), iid = FALSE), error = function(e) NULL)
    if (!is.null(r)) out[as.character(tt)] <- as.numeric(r$AUC)[2]
  }
  out
}

rows <- list()
cov_rows <- list()
for (tg in targets) {
  ss <- fread(file.path(rres, paste0("TCGA_", tg$ds, "_", tg$target, "_module_ssGSEA.csv")), data.table = FALSE)
  cl <- clin[clin$histology == tg$h, , drop = FALSE]
  sam <- intersect(cl$sampleId, colnames(ex))
  cl <- cl[match(sam, cl$sampleId), , drop = FALSE]
  d <- data.frame(sampleId = sam,
                  AGE = as.numeric(cl$AGE),
                  stage_advanced = factor(cl$stage_advanced, levels = c("I-II", "III-IV")),
                  grade_high = factor(cl$grade_high, levels = c("G1-2", "G3-4")),
                  target_expr = as.numeric(ex[tg$target, sam]),
                  stringsAsFactors = FALSE)
  d <- merge(d, ss, by = "sampleId", all.x = TRUE)
  for (ep in names(endpoints)) {
    tc <- endpoints[[ep]][1]; ec <- endpoints[[ep]][2]
    d[[paste0(ep, "_time")]] <- as.numeric(cl[[tc]])
    d[[paste0(ep, "_event")]] <- as.numeric(cl[[ec]])
  }
  cat("==", tg$tag, "n samples:", nrow(d), "\n")
  score_cols <- intersect(c("target_expr", "module_pos", "module_neg", "MP_Score"), colnames(d))
  for (ep in names(endpoints)) {
    tc <- paste0(ep, "_time"); ec <- paste0(ep, "_event")
    for (sc in score_cols) {
      dd <- d[, c("sampleId", tc, ec, "AGE", "stage_advanced", "grade_high", sc)]
      colnames(dd)[ncol(dd)] <- "score"
      dd <- dd[complete.cases(dd), ]
      dd <- dd[dd[[tc]] > 0 & is.finite(dd$score) & dd[[ec]] %in% c(0, 1), ]
      if (nrow(dd) < 15 || sum(dd[[ec]]) < 3 || sd(dd$score) == 0) next
      dd$z <- as.numeric(scale(dd$score))
      # univariate
      fu <- tryCatch(coxph(Surv(dd[[tc]], dd[[ec]]) ~ z, data = dd), error = function(e) NULL)
      # clinical only and clinical + score (complete-case same dd)
      fc <- tryCatch(coxph(Surv(dd[[tc]], dd[[ec]]) ~ AGE + stage_advanced + grade_high, data = dd), error = function(e) NULL)
      ff <- tryCatch(coxph(Surv(dd[[tc]], dd[[ec]]) ~ z + AGE + stage_advanced + grade_high, data = dd), error = function(e) NULL)
      if (is.null(fu) || is.null(ff)) next
      su <- summary(fu); cu <- su$coefficients["z", ]; ciu <- su$conf.int["z", ]
      sf <- summary(ff); cf <- sf$coefficients["z", ]; cif <- sf$conf.int["z", ]
      # covariate terms
      for (term in rownames(sf$coefficients)[-1]) {
        co <- sf$coefficients[term, ]; ci <- sf$conf.int[term, ]
        cov_rows[[paste(tg$tag, ep, sc, term)]] <- data.frame(
          subtype = tg$ds, target = tg$target, endpoint = ep, score = sc, term = term,
          n = nrow(dd), events = sum(dd[[ec]]), HR = as.numeric(co["exp(coef)"]),
          CI_low = as.numeric(ci["lower .95"]), CI_high = as.numeric(ci["upper .95"]),
          P = as.numeric(co["Pr(>|z|)"])
        )
      }
      # C-index (higher risk -> shorter survival)
      c_uni <- tryCatch(concordance(Surv(dd[[tc]], dd[[ec]]) ~ z, data = dd, reverse = TRUE)$concordance, error = function(e) NA)
      lp_clin <- if (!is.null(fc)) tryCatch(as.numeric(predict(fc, type = "lp")), error = function(e) rep(NA_real_, nrow(dd))) else rep(NA_real_, nrow(dd))
      lp_full <- tryCatch(as.numeric(predict(ff, type = "lp")), error = function(e) rep(NA_real_, nrow(dd)))
      c_clin <- if (all(is.finite(lp_clin))) tryCatch(concordance(Surv(dd[[tc]], dd[[ec]]) ~ lp_clin, reverse = TRUE)$concordance, error = function(e) NA) else NA
      c_full <- if (all(is.finite(lp_full))) tryCatch(concordance(Surv(dd[[tc]], dd[[ec]]) ~ lp_full, reverse = TRUE)$concordance, error = function(e) NA) else NA
      # LRT added value over clinical
      lrt_p <- NA
      if (!is.null(fc)) {
        an <- tryCatch(anova(fc, ff, test = "LRT"), error = function(e) NULL)
        if (!is.null(an)) lrt_p <- an$`Pr(>|Chi|)`[2]
      }
      # PH diagnostics
      ph_score <- NA; ph_global <- NA
      zph <- tryCatch(cox.zph(ff), error = function(e) NULL)
      if (!is.null(zph)) {
        if ("z" %in% rownames(zph$table)) ph_score <- as.numeric(zph$table["z", "p"])
        ph_global <- as.numeric(zph$table["GLOBAL", "p"])
      }
      auc_uni <- get_auc(dd[[tc]], dd[[ec]], dd$z)
      auc_full <- get_auc(dd[[tc]], dd[[ec]], lp_full)
      rows[[paste(tg$tag, ep, sc)]] <- data.frame(
        subtype = tg$ds, target = tg$target, endpoint = ep, score = sc,
        n = nrow(dd), events = sum(dd[[ec]]),
        HR_uni = as.numeric(cu["exp(coef)"]), CI_low_uni = as.numeric(ciu["lower .95"]), CI_high_uni = as.numeric(ciu["upper .95"]), P_uni = as.numeric(cu["Pr(>|z|)"]),
        HR_adj = as.numeric(cf["exp(coef)"]), CI_low_adj = as.numeric(cif["lower .95"]), CI_high_adj = as.numeric(cif["upper .95"]),
        P_adj = as.numeric(cf["Pr(>|z|)"]),
        C_index_uni = c_uni, C_index_clinical = c_clin, C_index_full = c_full, delta_C = c_full - c_clin,
        LRT_P_added = lrt_p, PH_P_score = ph_score, PH_P_global = ph_global,
        AUC_12m_uni = auc_uni["12"], AUC_24m_uni = auc_uni["24"], AUC_36m_uni = auc_uni["36"],
        AUC_12m_full = auc_full["12"], AUC_24m_full = auc_full["24"], AUC_36m_full = auc_full["36"],
        stringsAsFactors = FALSE
      )
    }
  }
}
res <- do.call(rbind, rows); rownames(res) <- NULL
# FDR within subtype x endpoint for adjusted P
res$FDR_adj_within_subtype_endpoint <- ave(res$P_adj, interaction(res$subtype, res$endpoint), FUN = function(p) p.adjust(p, "BH"))
fwrite(res, file.path(tab_dir, "tcga_multivariable_cox_summary.csv"))
if (length(cov_rows)) {
  covdf <- do.call(rbind, cov_rows); rownames(covdf) <- NULL
  fwrite(covdf, file.path(tab_dir, "tcga_multivariable_covariates.csv"))
}
print(res[, c("subtype", "target", "endpoint", "score", "n", "events", "HR_uni", "P_uni", "HR_adj", "P_adj", "C_index_uni", "C_index_full", "delta_C", "LRT_P_added", "PH_P_score", "PH_P_global")])
cat("Saved:", file.path(tab_dir, "tcga_multivariable_cox_summary.csv"), "\n")