# -*- coding: utf-8 -*-
suppressPackageStartupMessages({library(survival); library(data.table)})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮"
dat <- fread(file.path(root, "data", "TCGA", "TCGA_CESC_110MP_clinical_expr.csv"), data.table = FALSE)
genes <- toupper(trimws(readLines(file.path(root, "..", "巨胞饮相关基因列表.txt"), warn = FALSE)))
genes <- unique(genes[genes != ""])
expr_genes <- intersect(genes, colnames(dat))
resdir <- file.path(root, "results"); dir.create(resdir, showWarnings = FALSE, recursive = TRUE)

endpoints <- list(
  OS = c("OS_time", "OS_event"),
  PFS = c("PFS_time", "PFS_event"),
  DSS = c("DSS_time", "DSS_event")
)
histologies <- c("Squamous", "Adeno")
out <- list()
for (h in histologies) {
  dh <- dat[dat$histology == h, ]
  for (ep in names(endpoints)) {
    tc <- endpoints[[ep]][1]; ec <- endpoints[[ep]][2]
    for (g in expr_genes) {
      d <- dh[, c(tc, ec, g)]
      d <- d[complete.cases(d), ]
      d <- d[d[[tc]] > 0 & is.finite(d[[tc]]) & is.finite(d[[g]]), ]
      if (nrow(d) < 15 || length(unique(d[[ec]])) < 2) next
      if (sd(d[[g]]) == 0 || sum(d[[ec]]) < 3) next
      d$z <- as.numeric(scale(d[[g]]))
      fit <- tryCatch(coxph(Surv(d[[tc]], d[[ec]]) ~ z, data = d), error = function(e) NULL)
      if (is.null(fit)) next
      s <- summary(fit)
      co <- s$coefficients[1, ]
      ci <- s$conf.int[1, ]
      out[[length(out) + 1]] <- data.frame(
        histology = h, endpoint = ep, gene = g,
        n = nrow(d), events = sum(d[[ec]]),
        HR_per_SD = as.numeric(co["exp(coef)"]),
        CI_low = as.numeric(ci["lower .95"]), CI_high = as.numeric(ci["upper .95"]),
        P = as.numeric(co["Pr(>|z|)"]),
        C_index = as.numeric(s$concordance[1])
      )
    }
  }
}
res <- rbindlist(out)
res[, FDR := p.adjust(P, method = "BH"), by = .(histology, endpoint)]
res[, FDR_global := p.adjust(P, method = "BH")]
setorder(res, histology, endpoint, P)
fwrite(res, file.path(resdir, "TCGA_CESC_110MP_perSD_Cox.csv"))

# summary counts
sm <- res[, .(n_genes = .N,
              P_lt_0.05 = sum(P < 0.05),
              FDR_lt_0.2 = sum(FDR < 0.2),
              FDR_lt_0.05 = sum(FDR < 0.05),
              HR_gt_1_P_lt_0.05 = sum(P < 0.05 & HR_per_SD > 1),
              HR_lt_1_P_lt_0.05 = sum(P < 0.05 & HR_per_SD < 1)), by = .(histology, endpoint)]
fwrite(sm, file.path(resdir, "TCGA_CESC_110MP_Cox_summary_counts.csv"))
print(sm)
cat("\nTop CSCC OS:\n"); print(head(res[histology == "Squamous" & endpoint == "OS", .(gene, n, events, HR_per_SD, CI_low, CI_high, P, FDR)], 15))
cat("\nTop CSCC PFS:\n"); print(head(res[histology == "Squamous" & endpoint == "PFS", .(gene, n, events, HR_per_SD, CI_low, CI_high, P, FDR)], 10))
cat("\nTop CSCC DSS:\n"); print(head(res[histology == "Squamous" & endpoint == "DSS", .(gene, n, events, HR_per_SD, CI_low, CI_high, P, FDR)], 10))
cat("\nTop ADC OS:\n"); print(head(res[histology == "Adeno" & endpoint == "OS", .(gene, n, events, HR_per_SD, CI_low, CI_high, P, FDR)], 10))