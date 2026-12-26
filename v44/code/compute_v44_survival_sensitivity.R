# v44 survival sensitivity analyses
# 1) TCGA-CESC: exclude zero-time censored records (time == 0 & event == 0)
# 2) TCGA-CSCC ITGB1 TME adjustment with the informative (time > 0) cohort
# 3) GSE44001: adjustment-model sensitivity (primary, stage-only, diameter > 0 subset)
suppressPackageStartupMessages(library(survival))
base <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
st <- file.path(base, "08_manuscript/v44_high_density/source_tables")
genes <- c("GSK3B","ARPC1B","PIK3CA","ITGB1","SLC38A7","ARPC5","PARD6B","CTNNB1","DHODH","ACTR2")

# ---------------- 1) TCGA-CESC ----------------
e <- readRDS(file.path(base, "04_downstream_chain/data/TCGA_CESC_expr_log2.rds"))
cl <- readRDS(file.path(base, "04_downstream_chain/data/TCGA_CESC_clinical.rds"))
rows <- list(); diffs <- list(); audit <- list()
for (h in c("Squamous","Adeno")) {
  d <- cl[cl$histology == h, ]
  sam <- ifelse(d$sampleId %in% colnames(e), d$sampleId, paste0(d$sampleId, "-01"))
  keep <- sam %in% colnames(e); d <- d[keep, ]; sam <- sam[keep]
  dd0 <- data.frame(time = d$OS_time, event = d$OS_event)
  dd0 <- dd0[complete.cases(dd0), ]
  audit[[length(audit) + 1]] <- data.frame(
    cohort = ifelse(h == "Squamous", "TCGA-CSCC", "TCGA-ADC"),
    n_nonmissing_followup = nrow(dd0),
    zero_time_censored = sum(dd0$time == 0 & dd0$event == 0),
    informative_n = sum(dd0$time > 0), events = sum(dd0$event),
    excluded_events = sum(dd0$time == 0 & dd0$event == 1), stringsAsFactors = FALSE)
  for (g in genes) {
    z <- as.numeric(scale(as.numeric(e[g, sam])))
    dd <- data.frame(time = d$OS_time, event = d$OS_event, z = z)
    dd <- dd[complete.cases(dd) & is.finite(dd$z) & dd$time >= 0, ]
    f0 <- coxph(Surv(time, event) ~ z, data = dd); s0 <- summary(f0)
    d1 <- dd[dd$time > 0, ]
    f1 <- coxph(Surv(time, event) ~ z, data = d1); s1 <- summary(f1)
    rows[[length(rows) + 1]] <- data.frame(
      cohort = paste0("TCGA-CESC ", ifelse(h == "Squamous", "CSCC", "ADC")),
      endpoint = "OS", gene = g, n = nrow(d1), events = sum(d1$event),
      HR = s1$conf.int[1, "exp(coef)"], CI_low = s1$conf.int[1, "lower .95"],
      CI_high = s1$conf.int[1, "upper .95"], P = s1$coefficients[1, "Pr(>|z|)"],
      stringsAsFactors = FALSE)
    diffs[[length(diffs) + 1]] <- data.frame(
      cohort = paste0("TCGA-", ifelse(h == "Squamous", "CSCC", "ADC")), gene = g,
      HR_abs_diff = abs(s0$conf.int[1, "exp(coef)"] - s1$conf.int[1, "exp(coef)"]),
      P_abs_diff = abs(s0$coefficients[1, "Pr(>|z|)"] - s1$coefficients[1, "Pr(>|z|)"]),
      stringsAsFactors = FALSE)
  }
}
tc <- do.call(rbind, rows); write.csv(tc, file.path(st, "v41_tcga_survival_9genes.csv"), row.names = FALSE)
audit_df <- do.call(rbind, audit); diffs_df <- do.call(rbind, diffs)
audit_df$max_abs_HR_difference <- audit_df$cohort |> sapply(function(x) max(diffs_df$HR_abs_diff[diffs_df$cohort == x]))
audit_df$max_abs_P_difference <- audit_df$cohort |> sapply(function(x) max(diffs_df$P_abs_diff[diffs_df$cohort == x]))
write.csv(audit_df, file.path(st, "v44_tcga_zero_time_audit.csv"), row.names = FALSE)
write.csv(diffs_df, file.path(st, "v44_tcga_zero_time_sensitivity.csv"), row.names = FALSE)

# ---------------- 2) TCGA-CSCC ITGB1 TME sensitivity ----------------
tme <- read.csv(file.path(base, "optimization_v4/01_tcga_multiomics/tables/table_TME_scores.csv"), check.names = FALSE)
d <- cl[cl$histology == "Squamous", ]
sam <- ifelse(d$sampleId %in% colnames(e), d$sampleId, paste0(d$sampleId, "-01"))
keep <- sam %in% colnames(e) & !is.na(d$OS_time) & d$OS_time > 0
d <- d[keep, ]; sam <- sam[keep]
z <- as.numeric(scale(as.numeric(e["ITGB1", sam])))
md <- merge(data.frame(sample12 = substr(sam, 1, 12), time = d$OS_time,
                       event = d$OS_event, z = z), tme, by = "sample12")
fit_itgb1 <- function(vars, model) {
  X <- as.data.frame(md[, c("time", "event", "z", vars)]); X <- X[complete.cases(X), ]
  f <- coxph(as.formula(paste("Surv(time,event)~", paste(c("z", vars), collapse = "+"))), data = X)
  s <- summary(f)
  data.frame(model = model, n = nrow(X), events = sum(X$event), term = "ITGB1_z",
             HR = s$conf.int["z", "exp(coef)"], CI_low = s$conf.int["z", "lower .95"],
             CI_high = s$conf.int["z", "upper .95"], P = s$coefficients["z", "Pr(>|z|)"],
             stringsAsFactors = FALSE)
}
tres <- rbind(
  fit_itgb1(character(0), "none"), fit_itgb1("TME_CAF", "CAF"),
  fit_itgb1("TME_Macrophage", "Macrophage"), fit_itgb1("TME_Cytotoxic", "Cytotoxic"),
  fit_itgb1("TME_Tcell", "Tcell"), fit_itgb1("TME_Endothelial", "Endothelial"),
  fit_itgb1(c("TME_CAF", "TME_Macrophage", "TME_Cytotoxic"), "CAF_Macro_Cyto"))
write.csv(tres, file.path(st, "v42_survival_ITGB1_TME_sensitivity.csv"), row.names = FALSE)

# ---------------- 3) GSE44001 adjustment sensitivity ----------------
g <- read.csv(file.path(st, "v41_gse44001_9genes_clinical.csv"), check.names = FALSE)
g$stage_high <- as.integer(g$Stage %in% c("IB2", "IIA"))
out <- list()
for (gname in genes) {
  g$z <- as.numeric(scale(g[[gname]]))
  specs <- list(
    list(model = "primary_adjusted", dat = g, rhs = "z + diameter + stage_high",
         subset = "all_diameter_including_zero", adj = "tumour diameter + stage (IB2/IIA vs IA2/IB1)"),
    list(model = "stage_only", dat = g, rhs = "z + stage_high",
         subset = "all_diameter_including_zero", adj = "stage (IB2/IIA vs IA2/IB1) only"),
    list(model = "diameter_gt0_adjusted", dat = g[g$diameter > 0, ], rhs = "z + diameter + stage_high",
         subset = "diameter_gt0", adj = "tumour diameter + stage (IB2/IIA vs IA2/IB1)"))
  for (sp in specs) {
    d <- sp$dat
    f <- coxph(as.formula(paste("Surv(dfs_months, dfs_event) ~", sp$rhs)), data = d)
    s <- summary(f)
    out[[length(out) + 1]] <- data.frame(
      gene = gname, model = sp$model, adjustment = sp$adj, subset = sp$subset,
      n = nrow(d), events = sum(d$dfs_event), HR = s$conf.int["z", "exp(coef)"],
      CI_low = s$conf.int["z", "lower .95"], CI_high = s$conf.int["z", "upper .95"],
      P = s$coefficients["z", "Pr(>|z|)"], stringsAsFactors = FALSE)
  }
}
write.csv(do.call(rbind, out), file.path(st, "v44_gse44001_adjustment_sensitivity.csv"), row.names = FALSE)
cat("v44 survival sensitivity tables written to", st, "\n")