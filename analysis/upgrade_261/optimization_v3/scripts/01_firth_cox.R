# 01_firth_cox.R
# Firth-penalized multivariable Cox for TCGA-CESC (complements v2 coxph).
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(coxphf)
})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
ddir <- file.path(up, "04_downstream_chain", "data")
rres <- file.path(up, "04_downstream_chain", "results")
v2dir <- file.path(up, "optimization_v2", "03_tcga_multivariable", "tables")
out_dir <- file.path(up, "optimization_v3", "01_firth_cox")
tab_dir <- file.path(out_dir, "tables"); dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
log_dir <- file.path(up, "optimization_v3", "logs"); dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(log_dir, "01_firth_cox.log"), split = TRUE)
cat("=== Firth Cox start:", as.character(Sys.time()), "===\n")

ex <- readRDS(file.path(ddir, "TCGA_CESC_expr_log2.rds"))
clin <- as.data.frame(readRDS(file.path(ddir, "TCGA_CESC_clinical.rds")))
v2 <- fread(file.path(v2dir, "tcga_multivariable_cox_summary.csv"), data.table = FALSE)
targets <- list(
  list(ds = "SCC", h = "Squamous", target = "ITGB1", tag = "SCC_ITGB1"),
  list(ds = "ADC", h = "Adeno", target = "ARPC1B", tag = "ADC_ARPC1B"),
  list(ds = "ADC", h = "Adeno", target = "ACTR2", tag = "ADC_ACTR2"),
  list(ds = "ADC", h = "Adeno", target = "ITGB1", tag = "ADC_ITGB1")
)
endpoints <- list(OS = c("OS_time", "OS_event"), PFS = c("PFS_time", "PFS_event"), DSS = c("DSS_time", "DSS_event"))
rows <- list()
for (tg in targets) {
  ss <- fread(file.path(rres, paste0("TCGA_", tg$ds, "_", tg$target, "_module_ssGSEA.csv")), data.table = FALSE)
  cl <- clin[clin$histology == tg$h, , drop = FALSE]
  sam <- intersect(cl$sampleId, colnames(ex))
  cl <- cl[match(sam, cl$sampleId), , drop = FALSE]
  d <- data.frame(sampleId = sam, AGE = as.numeric(cl$AGE),
                  stage_advanced = factor(cl$stage_advanced, levels = c("I-II", "III-IV")),
                  grade_high = factor(cl$grade_high, levels = c("G1-2", "G3-4")),
                  target_expr = as.numeric(ex[tg$target, sam]), stringsAsFactors = FALSE)
  d <- merge(d, ss, by = "sampleId", all.x = TRUE)
  for (ep in names(endpoints)) {
    d[[paste0(ep, "_time")]] <- as.numeric(cl[[endpoints[[ep]][1]]])
    d[[paste0(ep, "_event")]] <- as.numeric(cl[[endpoints[[ep]][2]]])
  }
  score_cols <- intersect(c("target_expr", "module_pos", "module_neg", "MP_Score"), colnames(d))
  for (ep in names(endpoints)) {
    tc <- paste0(ep, "_time"); ec <- paste0(ep, "_event")
    for (sc in score_cols) {
      key <- paste(tg$tag, ep, sc)
      v2row <- v2[v2$subtype == tg$ds & v2$target == tg$target & v2$endpoint == ep & v2$score == sc, , drop = FALSE]
      if (nrow(v2row) != 1) next
      dd <- d[, c("sampleId", tc, ec, "AGE", "stage_advanced", "grade_high", sc)]
      colnames(dd)[ncol(dd)] <- "score"
      dd <- dd[complete.cases(dd), , drop = FALSE]
      dd <- dd[dd[[tc]] > 0 & is.finite(dd$score) & dd[[ec]] %in% c(0, 1), , drop = FALSE]
      if (nrow(dd) < 15 || sum(dd[[ec]]) < 3 || sd(dd$score) == 0) next
      dd$z <- as.numeric(scale(dd$score))
      f0 <- tryCatch(coxphf(Surv(dd[[tc]], dd[[ec]]) ~ AGE + stage_advanced + grade_high,
                            data = dd, pl = TRUE, firth = TRUE, maxit = 200), error = function(e) NULL)
      f1 <- tryCatch(coxphf(Surv(dd[[tc]], dd[[ec]]) ~ z + AGE + stage_advanced + grade_high,
                            data = dd, pl = TRUE, firth = TRUE, maxit = 200), error = function(e) NULL)
      if (!is.null(f1) && is.na(f1$prob["z"])) {
        f1 <- tryCatch(coxphf(Surv(dd[[tc]], dd[[ec]]) ~ z + AGE + stage_advanced + grade_high,
                              data = dd, pl = TRUE, firth = TRUE, maxit = 500, maxstep = 0.1), error = function(e) f1)
      }
      if (is.null(f1)) {
        cat("FAILED:", key, "\n")
        rows[[key]] <- data.frame(subtype = tg$ds, target = tg$target, endpoint = ep, score = sc,
                                  n = nrow(dd), events = sum(dd[[ec]]), HR_firth = NA_real_,
                                  CI_low_firth = NA_real_, CI_high_firth = NA_real_, P_firth = NA_real_,
                                  LRT_firth_P = NA_real_, HR_adj_v2 = v2row$HR_adj[1], P_adj_v2 = v2row$P_adj[1],
                                  stringsAsFactors = FALSE)
        next
      }
      co <- f1$coefficients["z"]
      hr <- exp(as.numeric(co))
      lo <- as.numeric(f1$ci.lower["z"]); hi <- as.numeric(f1$ci.upper["z"])
      pv <- as.numeric(f1$prob["z"])
      lrt_p <- NA_real_; ll0 <- NA_real_; ll1 <- as.numeric(f1$loglik[1])
      if (!is.null(f0)) {
        ll0 <- as.numeric(f0$loglik[1])
        lrt <- max(0, 2 * (ll1 - ll0))
        lrt_p <- pchisq(lrt, df = 1, lower.tail = FALSE)
      }
      rows[[key]] <- data.frame(
        subtype = tg$ds, target = tg$target, endpoint = ep, score = sc,
        n = nrow(dd), events = sum(dd[[ec]]),
        HR_firth = hr, CI_low_firth = lo, CI_high_firth = hi, P_firth = pv,
        logLik_firth_full = ll1, logLik_firth_null = ll0, LRT_firth = 2 * (ll1 - ll0), LRT_firth_P = lrt_p,
        HR_adj_v2 = v2row$HR_adj[1], CI_low_adj_v2 = v2row$CI_low_adj[1], CI_high_adj_v2 = v2row$CI_high_adj[1],
        P_adj_v2 = v2row$P_adj[1], PH_P_score_v2 = v2row$PH_P_score[1],
        firth_iter = as.numeric(f1$iter[1]),
        stringsAsFactors = FALSE
      )
      cat(sprintf("%s %s %s: n=%d ev=%d Firth HR=%.3f (%.2f-%.2f) P=%.3g; v2 HR=%.3f P=%.3g\n",
                  tg$tag, ep, sc, nrow(dd), sum(dd[[ec]]), hr, lo, hi, pv, v2row$HR_adj[1], v2row$P_adj[1]))
    }
  }
}
res <- do.call(rbind, rows); rownames(res) <- NULL
fwrite(res, file.path(tab_dir, "tcga_firth_cox_summary.csv"))
cat("Rows:", nrow(res), "\n")
print(res[res$endpoint == "OS", c("subtype", "target", "score", "n", "events", "HR_firth", "CI_low_firth", "CI_high_firth", "P_firth", "LRT_firth_P", "HR_adj_v2", "P_adj_v2")])
cat("=== Done:", as.character(Sys.time()), "===\n")
sink()