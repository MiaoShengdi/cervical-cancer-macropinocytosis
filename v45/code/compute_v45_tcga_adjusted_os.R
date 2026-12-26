# v45 TCGA-CSCC adjusted overall-survival sensitivity
# Complete-case multivariable Cox models:
#   Model A: age + stage (I-II vs III-IV)
#   Model B: age + stage + grade (G1-G2 vs G3-G4)
# Gene expression is z-scaled across all primary CSCC tumours with expression (n = 250),
# matching the scaling used for the univariable TCGA-CSCC OS models.
suppressPackageStartupMessages(library(survival))
base <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
st <- file.path(base, "08_manuscript/v45_high_density/source_tables")
genes <- c("GSK3B","ARPC1B","PIK3CA","ITGB1","SLC38A7","ARPC5","PARD6B","CTNNB1","DHODH","ACTR2")
e <- readRDS(file.path(base, "04_downstream_chain/data/TCGA_CESC_expr_log2.rds"))
cl <- readRDS(file.path(base, "04_downstream_chain/data/TCGA_CESC_clinical.rds"))
cs <- cl[cl$histology == "Squamous", ]
cs_sam <- ifelse(cs$sampleId %in% colnames(e), cs$sampleId, paste0(cs$sampleId, "-01"))
ok <- cs_sam %in% colnames(e)
cs <- cs[ok, ]; cs_sam <- cs_sam[ok]
z_all <- lapply(genes, function(g) setNames(as.numeric(scale(as.numeric(e[g, cs_sam]))), cs_sam))
names(z_all) <- genes
keep <- !is.na(cs$OS_time) & cs$OS_time > 0
d <- cs[keep, ]; sam <- cs_sam[keep]
out <- list()
for (g in genes) {
  dd <- data.frame(
    time = d$OS_time, event = d$OS_event, z = as.numeric(z_all[[g]][sam]),
    age = d$AGE,
    stage = factor(d$stage_advanced, levels = c("I-II", "III-IV")),
    grade = factor(d$grade_high, levels = c("G1-2", "G3-4"))
  )
  dd1 <- dd[complete.cases(dd[, c("time","event","z","age","stage")]), ]
  dd2 <- dd[complete.cases(dd[, c("time","event","z","age","stage","grade")]), ]
  f1 <- coxph(Surv(time, event) ~ z + age + stage, data = dd1)
  f2 <- coxph(Surv(time, event) ~ z + age + stage + grade, data = dd2)
  s1 <- summary(f1); s2 <- summary(f2)
  out[[g]] <- data.frame(
    gene = g,
    n_age_stage = nrow(dd1), events_age_stage = sum(dd1$event),
    HR_age_stage = s1$conf.int[1, "exp(coef)"],
    CI_low_age_stage = s1$conf.int[1, "lower .95"],
    CI_high_age_stage = s1$conf.int[1, "upper .95"],
    P_age_stage = s1$coefficients[1, "Pr(>|z|)"],
    n_age_stage_grade = nrow(dd2), events_age_stage_grade = sum(dd2$event),
    HR_age_stage_grade = s2$conf.int[1, "exp(coef)"],
    CI_low_age_stage_grade = s2$conf.int[1, "lower .95"],
    CI_high_age_stage_grade = s2$conf.int[1, "upper .95"],
    P_age_stage_grade = s2$coefficients[1, "Pr(>|z|)"],
    stringsAsFactors = FALSE
  )
}
res <- do.call(rbind, out)
write.csv(res, file.path(st, "v45_tcga_cscc_adjusted_os.csv"), row.names = FALSE)
print(res, digits = 4)
