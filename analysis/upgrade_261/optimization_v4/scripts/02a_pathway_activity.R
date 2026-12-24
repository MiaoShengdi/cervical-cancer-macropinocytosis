# 02a_pathway_activity.R
# ssGSEA pathway / mechanotransduction / macropinocytosis program in TCGA-CESC
suppressPackageStartupMessages({
  library(data.table); library(GSVA); library(msigdbr); library(survival)
})
v4 <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v4"
inp <- file.path(v4, "inputs")
tabdir <- file.path(v4, "02_pathway_tf", "tables"); dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)
targets <- c("ITGB1", "ARPC1B", "ACTR2")

# expression tumors
expr_dt <- fread(file.path(inp, "HiSeqV2.gz"))
expr <- as.matrix(expr_dt[, -1, with = FALSE]); rownames(expr) <- expr_dt[[1]]
samp_t <- colnames(expr)[substr(colnames(expr), 14, 15) == "01"]
expr_t <- expr[, samp_t, drop = FALSE]; colnames(expr_t) <- substr(samp_t, 1, 12)

# gene sets
h_names <- c("HALLMARK_IL6_JAK_STAT3_SIGNALING", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
             "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
             "HALLMARK_TGF_BETA_SIGNALING", "HALLMARK_HYPOXIA", "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
             "HALLMARK_MTORC1_SIGNALING", "HALLMARK_PI3K_AKT_MTOR_SIGNALING", "HALLMARK_APICAL_JUNCTION")
c2_names <- c("KEGG_FOCAL_ADHESION", "KEGG_REGULATION_OF_ACTIN_CYTOSKELETON",
              "KEGG_ECM_RECEPTOR_INTERACTION", "REACTOME_INTEGRIN_SIGNALING",
              "PID_INTEGRIN1_PATHWAY", "PID_AVB3_INTEGRIN_PATHWAY", "KANAI_YAP_TAZ_UP",
              "ASTIER_INTEGRIN_SIGNALING", "BIOCARTA_INTEGRIN_PATHWAY")
h <- as.data.table(msigdbr(species = "Homo sapiens", collection = "H"))
c2 <- as.data.table(msigdbr(species = "Homo sapiens", collection = "C2"))
sets <- c(split(h[gs_name %in% h_names]$gene_symbol, h[gs_name %in% h_names]$gs_name),
          split(c2[gs_name %in% c2_names]$gene_symbol, c2[gs_name %in% c2_names]$gs_name))
# manual sets
mp <- trimws(readLines("E:/宫颈癌巨胞饮(Macropinocytosis)探究/巨胞饮相关基因列表.txt", warn = FALSE)); mp <- unique(mp[mp != ""])
sets$MP110_macropinocytosis <- mp
sets$Adhesion_machinery <- c("ITGB1","ITGAV","ITGB3","PTK2","SRC","PXN","VCL","ACTN1","ACTN4","TLN1","ZYX",
  "RHOA","ROCK1","ROCK2","RAC1","CDC42","DIAPH1","WASF2","ARPC1B","ACTR2","ACTR3","ACTB","ACTG1","MYH9")
sets <- lapply(sets, function(z) intersect(unique(z), rownames(expr_t)))
sets <- sets[lengths(sets) >= 5]
cat("gene sets used:", length(sets), "\n"); print(lengths(sets))

# ssGSEA
gs <- tryCatch({
  par <- gsvaParam(expr_t, sets, kcdf = "Gaussian", minSize = 5, maxSize = 2000)
  gsva(par, verbose = FALSE)
}, error = function(e) {
  cat("gsvaParam failed:", conditionMessage(e), "\n")
  gsva(expr_t, sets, method = "ssgsea", kcdf = "Gaussian", ssgsea.norm = TRUE, verbose = FALSE)
})
sc <- as.data.table(t(gs), keep.rownames = "sample12")
setnames(sc, setdiff(names(sc), "sample12"), sub("^", "P_", setdiff(names(sc), "sample12")))
fwrite(sc, file.path(tabdir, "table_pathway_ssgsea_scores.csv"))

# histology from multiomics feature table
feat <- fread(file.path(v4, "01_tcga_multiomics", "tables", "table_sample_level_features.csv"))
feat <- feat[, .(sample12, histology)]
sc <- merge(sc, feat, by = "sample12", all.x = TRUE)

# target-pathway correlations
cor_all <- rbindlist(lapply(targets, function(g) {
  y <- as.numeric(expr_t[g, match(sc$sample12, colnames(expr_t))])
  rbindlist(lapply(setdiff(names(sc), c("sample12", "histology")), function(s) {
    ct <- suppressWarnings(cor.test(y, sc[[s]], method = "spearman", exact = FALSE))
    data.table(target = g, pathway = sub("^P_", "", s), n = nrow(sc), rho = unname(ct$estimate), p = ct$p.value)
  }))
}))
cor_all[, fdr := p.adjust(p, method = "BH"), by = target]
fwrite(cor_all, file.path(tabdir, "table_pathway_target_cor.csv"))

# leave-target-out sensitivity: remove each target from each gene set before scoring
overlap <- rbindlist(lapply(targets, function(g) {
  data.table(target = g, pathway = names(sets), target_in_set = sapply(sets, function(z) g %in% z))
}))
fwrite(overlap, file.path(tabdir, "table_pathway_target_overlap.csv"))
loo_list <- lapply(targets, function(g) {
  sets_loo <- lapply(sets, function(z) setdiff(z, g))
  sets_loo <- sets_loo[lengths(sets_loo) >= 5]
  gs_loo <- gsva(gsvaParam(expr_t, sets_loo, kcdf = "Gaussian", minSize = 5, maxSize = 2000), verbose = FALSE)
  sc_loo <- as.data.table(t(gs_loo), keep.rownames = "sample12")
  y <- as.numeric(expr_t[g, match(sc_loo$sample12, colnames(expr_t))])
  rbindlist(lapply(setdiff(names(sc_loo), "sample12"), function(s) {
    ct <- suppressWarnings(cor.test(y, sc_loo[[s]], method = "spearman", exact = FALSE))
    data.table(target = g, pathway = sub("^P_", "", s), n = nrow(sc_loo),
               rho_loo = unname(ct$estimate), p_loo = ct$p.value)
  }))
})
cor_loo <- rbindlist(loo_list)
cor_loo[, fdr_loo := p.adjust(p_loo, method = "BH"), by = target]
cor_all <- merge(cor_all, overlap, by = c("target", "pathway"), all.x = TRUE)
cor_all <- merge(cor_all, cor_loo, by = c("target", "pathway"), all.x = TRUE)
fwrite(cor_all, file.path(tabdir, "table_pathway_target_cor.csv"))
cat("LOO top correlations:\n")
print(cor_all[order(p_loo)][, head(.SD, 6), by = target][, .(target, pathway, target_in_set, rho, rho_loo = round(rho_loo, 3), p_loo = signif(p_loo, 3), fdr_loo = signif(fdr_loo, 3))])

cor_hist <- rbindlist(lapply(c("SCC", "ADC"), function(gr) {
  ss <- sc[histology == gr]
  if (nrow(ss) < 20) return(NULL)
  rbindlist(lapply(targets, function(g) {
    y <- as.numeric(expr_t[g, match(ss$sample12, colnames(expr_t))])
    rbindlist(lapply(setdiff(names(ss), c("sample12", "histology")), function(s) {
      ct <- suppressWarnings(cor.test(y, ss[[s]], method = "spearman", exact = FALSE))
      data.table(histology = gr, target = g, pathway = sub("^P_", "", s), n = nrow(ss),
                 rho = unname(ct$estimate), p = ct$p.value)
    }))
  }))
}))
if (nrow(cor_hist) > 0) cor_hist[, fdr := p.adjust(p, method = "BH"), by = .(histology, target)]
fwrite(cor_hist, file.path(tabdir, "table_pathway_target_cor_by_histology.csv"))

# OS Cox (v2-compatible clinical filters)
clin <- readRDS("E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/04_downstream_chain/data/TCGA_CESC_clinical.rds")
setDT(clin); clin[, sample12 := substr(sampleId, 1, 12)]
clin <- clin[stage_advanced %in% c("I-II", "III-IV") & grade_high %in% c("G1-2", "G3-4") & !is.na(OS_time) & !is.na(OS_event)]
sc_cox <- copy(sc); sc_cox[, histology := NULL]
d <- merge(clin, sc_cox, by = "sample12")
d <- d[sample12 %in% colnames(expr_t)]
cat("Cox clinical matched n:", nrow(d), "events:", sum(d$OS_event), "\n")
d[, stage_f := factor(stage_advanced, levels = c("I-II", "III-IV"))]
d[, grade_f := factor(grade_high, levels = c("G1-2", "G3-4"))]
d[, hist_f := factor(histology, levels = c("Adeno", "Squamous"))]
cox_one <- function(dd, s, add_hist = FALSE) {
  dd <- copy(dd); dd[, z := as.numeric(scale(get(s)))]
  f <- if (add_hist) Surv(OS_time, OS_event) ~ z + AGE + stage_f + grade_f + hist_f else Surv(OS_time, OS_event) ~ z + AGE + stage_f + grade_f
  fit <- tryCatch(coxph(f, data = dd), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  sm <- summary(fit)$coefficients
  if (!"z" %in% rownames(sm)) return(NULL)
  ph <- tryCatch(cox.zph(fit)$table["z", "p"], error = function(e) NA_real_)
  data.table(pathway = sub("^P_", "", s), n = fit$n, events = fit$nevent,
             HR = sm["z", "exp(coef)"], CI_low = exp(sm["z", "coef"] - 1.96 * sm["z", "se(coef)"]),
             CI_high = exp(sm["z", "coef"] + 1.96 * sm["z", "se(coef)"]),
             P = sm["z", "Pr(>|z|)"], PH_P = ph)
}
paths <- setdiff(names(sc), c("sample12", "histology"))
cox_all <- rbindlist(lapply(paths, function(s) cox_one(d, s, add_hist = TRUE)))
cox_all[, subgroup := "All_CESC_adj_histology"]
cox_scc <- rbindlist(lapply(paths, function(s) cox_one(d[histology == "Squamous"], s, add_hist = FALSE)))
cox_scc[, subgroup := "SCC"]
cox_adc <- rbindlist(lapply(paths, function(s) cox_one(d[histology == "Adeno"], s, add_hist = FALSE)))
cox_adc[, subgroup := "ADC"]
cox <- rbindlist(list(cox_all, cox_scc, cox_adc), fill = TRUE)
cox[, fdr := p.adjust(P, method = "BH"), by = subgroup]
fwrite(cox, file.path(tabdir, "table_pathway_os_cox.csv"))
cat("Done. top correlations:\n")
print(cor_all[order(p)][, head(.SD, 12), by = target][, .(target, pathway, target_in_set, n = n.x, rho = round(rho, 3), p = signif(p, 3), fdr = signif(fdr, 3))])
cat("Top Cox (All):\n")
print(cox_all[order(P)][1:10, .(pathway, HR = round(HR, 3), CI_low = round(CI_low, 3), CI_high = round(CI_high, 3), P = signif(P, 3), PH_P = round(PH_P, 3))])