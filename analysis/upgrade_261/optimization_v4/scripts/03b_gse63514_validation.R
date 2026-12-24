# 03b_gse63514_validation.R
# Independent cervical progression cohort (GSE63514, laser-capture epithelium)
suppressPackageStartupMessages({
  library(data.table); library(GSVA); library(msigdbr)
})
v4 <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v4"
outdir <- file.path(v4, "04_external_validation")
tabdir <- file.path(outdir, "tables"); dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)
targets <- c("ITGB1", "ARPC1B", "ACTR2")

meta <- fread(file.path(tabdir, "GSE63514_sample_metadata.csv"))
expr_dt <- fread(file.path(outdir, "data", "GSE63514_gene_expr.csv.gz"))
expr <- as.matrix(expr_dt[, -1]); rownames(expr) <- expr_dt$gene
meta <- meta[match(colnames(expr), sample_id)]
stopifnot(identical(meta$sample_id, colnames(expr)))
meta[, stage_ord := match(group, c("Normal", "CIN1", "CIN2", "CIN3", "Cancer")) - 1]
cat("GSE63514 dim:", dim(expr), "\n"); print(table(meta$group))

# gene sets (same definitions as 02a)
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
mp <- trimws(readLines("E:/宫颈癌巨胞饮(Macropinocytosis)探究/巨胞饮相关基因列表.txt", warn = FALSE)); mp <- unique(mp[mp != ""])
sets$MP110_macropinocytosis <- mp
sets$Adhesion_machinery <- c("ITGB1","ITGAV","ITGB3","PTK2","SRC","PXN","VCL","ACTN1","ACTN4","TLN1","ZYX",
  "RHOA","ROCK1","ROCK2","RAC1","CDC42","DIAPH1","WASF2","ARPC1B","ACTR2","ACTR3","ACTB","ACTG1","MYH9")
sets <- lapply(sets, function(z) intersect(unique(z), rownames(expr)))
sets <- sets[lengths(sets) >= 5]

# perturbation modules
mod_files <- c("modules_SCC_ITGB1.csv", "modules_ADC_ARPC1B.csv", "modules_ADC_ACTR2.csv")
mod_sets <- list()
for (f in mod_files) {
  m <- fread(file.path(v4, "..", "04_downstream_chain", "results", f))
  key <- sub("^modules_", "", sub("\\.csv$", "", f))
  for (mod in unique(m$module)) {
    genes <- intersect(m[module == mod]$gene, rownames(expr))
    if (length(genes) >= 3) mod_sets[[paste0("MOD_", key, "_", mod)]] <- genes
  }
}
cat("module sets kept:", paste(names(mod_sets), lengths(mod_sets), sep=":", collapse="; "), "\n")
all_sets <- c(sets, mod_sets)
gs <- gsva(gsvaParam(expr, all_sets, kcdf = "Gaussian", minSize = 3, maxSize = 2000), verbose = FALSE)
sc <- as.data.table(t(gs), keep.rownames = "sample_id")
setnames(sc, setdiff(names(sc), "sample_id"), sub("^", "P_", setdiff(names(sc), "sample_id")))
sc <- merge(meta[, .(sample_id, group, stage_ord)], sc, by = "sample_id")
fwrite(sc, file.path(tabdir, "table_GSE63514_ssgsea_scores.csv"))

# stage trend for targets
stage_tab <- rbindlist(lapply(targets, function(g) {
  y <- as.numeric(expr[g, match(sc$sample_id, colnames(expr))])
  rbindlist(lapply(c("Normal", "CIN1", "CIN2", "CIN3", "Cancer"), function(gr) {
    yy <- y[sc$group == gr]
    data.table(target = g, group = gr, n = length(yy), mean = mean(yy), sd = sd(yy))
  }))[, `:=`(kruskal_P = kruskal.test(y ~ factor(sc$group))$p.value,
              trend_rho = suppressWarnings(cor.test(y, sc$stage_ord, method = "spearman", exact = FALSE)$estimate),
              trend_P = suppressWarnings(cor.test(y, sc$stage_ord, method = "spearman", exact = FALSE)$p.value)), by = target]
}))
stage_tab[, cancer_vs_normal_log2FC := mean[group == "Cancer"] - mean[group == "Normal"], by = target]
stage_tab[, cancer_vs_normal_wilcox_P := {
  y <- as.numeric(expr[target[1], match(sc$sample_id, colnames(expr))])
  wilcox.test(y[sc$group == "Cancer"], y[sc$group == "Normal"], exact = FALSE)$p.value
}, by = target]
fwrite(stage_tab, file.path(tabdir, "table_GSE63514_target_stage.csv"))

# stage trend for pathways/modules
path_names <- names(all_sets)
stage_path <- rbindlist(lapply(path_names, function(s) {
  y <- sc[[paste0("P_", s)]]
  data.table(pathway = s, kruskal_P = kruskal.test(y ~ factor(sc$group))$p.value,
             trend_rho = suppressWarnings(cor.test(y, sc$stage_ord, method = "spearman", exact = FALSE)$estimate),
             trend_P = suppressWarnings(cor.test(y, sc$stage_ord, method = "spearman", exact = FALSE)$p.value),
             cancer_minus_normal = mean(y[sc$group == "Cancer"]) - mean(y[sc$group == "Normal"]),
             cancer_vs_normal_P = wilcox.test(y[sc$group == "Cancer"], y[sc$group == "Normal"], exact = FALSE)$p.value)
}))
stage_path[, trend_FDR := p.adjust(trend_P, method = "BH")]
fwrite(stage_path, file.path(tabdir, "table_GSE63514_pathway_stage.csv"))

# target-pathway/module correlations (all and cancer-only)
cor_gse <- rbindlist(lapply(c("All", "Cancer"), function(subset) {
  ss <- if (subset == "All") sc else sc[group == "Cancer"]
  rbindlist(lapply(targets, function(g) {
    y <- as.numeric(expr[g, match(ss$sample_id, colnames(expr))])
    rbindlist(lapply(path_names, function(s) {
      ct <- suppressWarnings(cor.test(y, ss[[paste0("P_", s)]], method = "spearman", exact = FALSE))
      data.table(subset = subset, target = g, pathway = s, n = nrow(ss), rho = unname(ct$estimate), p = ct$p.value)
    }))
  }))
}))
cor_gse[, fdr := p.adjust(p, method = "BH"), by = .(subset, target)]
fwrite(cor_gse, file.path(tabdir, "table_GSE63514_target_pathway_cor.csv"))

# cross-cohort concordance with TCGA LOO correlation
tc <- fread(file.path(v4, "02_pathway_tf", "tables", "table_pathway_target_cor.csv"))
tc <- tc[, .(target, pathway, tcga_rho = rho, tcga_rho_loo = rho_loo, tcga_p_loo = p_loo, tcga_fdr_loo = fdr_loo)]
cv <- merge(cor_gse[subset == "All", .(target, pathway, gse_n = n, gse_rho = rho, gse_p = p, gse_fdr = fdr)],
            tc, by = c("target", "pathway"))
conc <- cv[, .(n_pairs = .N,
               pearson_r = cor(tcga_rho_loo, gse_rho, method = "pearson"),
               spearman_rho = cor(tcga_rho_loo, gse_rho, method = "spearman"),
               sign_concordant_pct = 100 * mean(sign(tcga_rho_loo) == sign(gse_rho)),
               both_fdr_lt_0.05 = sum(tcga_fdr_loo < 0.05 & gse_fdr < 0.05)), by = target]
fwrite(cv, file.path(tabdir, "table_GSE63514_vs_TCGA_pathway_cor.csv"))
fwrite(conc, file.path(tabdir, "table_GSE63514_vs_TCGA_concordance.csv"))
cat("Stage target results:\n")
print(unique(stage_tab[, .(target, kruskal_P = signif(kruskal_P, 3), trend_rho = round(trend_rho, 3), trend_P = signif(trend_P, 3),
                           cancer_vs_normal_log2FC = round(cancer_vs_normal_log2FC, 3), cancer_vs_normal_wilcox_P = signif(cancer_vs_normal_wilcox_P, 3))]))
cat("Top GSE63514 pathway stage trends:\n")
print(stage_path[order(trend_P)][1:12, .(pathway, trend_rho = round(trend_rho, 3), trend_P = signif(trend_P, 3), trend_FDR = signif(trend_FDR, 3), cancer_minus_normal = round(cancer_minus_normal, 3))])
cat("Top GSE63514 pathway-target correlations:\n")
print(cor_gse[subset == "All" & grepl("^(KEGG|PID|Adhesion|MP110|HALLMARK_EPITHELIAL)", pathway)][order(p)][1:15, .(target, pathway, rho = round(rho, 3), p = signif(p, 3), fdr = signif(fdr, 3))])
cat("Cross-cohort concordance:\n"); print(conc)