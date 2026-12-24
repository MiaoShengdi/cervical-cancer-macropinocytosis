# 04a_prepare_tcga.R
# Prepare TCGA-CESC full expression + clinical (CSCC/ADC) and compute ssGSEA MP/immune scores.
suppressPackageStartupMessages({
  library(data.table)
  library(GSVA)
  library(msigdbr)
})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
out_dir <- file.path(up, "04_downstream_chain"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
data_dir <- file.path(out_dir, "data"); dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
res_dir <- file.path(out_dir, "results"); dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(up, "logs", "04a_tcga_prepare.log"), split = TRUE)
cat("=== TCGA prepare:", as.character(Sys.time()), "===\n")

expr_file <- "E:/宫颈腺癌sceqtl/6.TCGA_PRMT2验证/data/CESC_HiSeqV2.gz"
clin_file <- file.path(root, "多组学整合_巨胞饮", "data", "TCGA", "TCGA_CESC_110MP_clinical_expr.csv")
mp_genes <- unique(toupper(trimws(readLines(file.path(root, "巨胞饮相关基因列表.txt"), warn = FALSE))))
mp_genes <- mp_genes[mp_genes != ""]

cat("Reading TCGA expression...\n")
ex <- fread(expr_file, data.table = FALSE)
genes <- toupper(as.character(ex[[1]]))
ex <- as.matrix(ex[, -1, drop = FALSE]); storage.mode(ex) <- "numeric"
rownames(ex) <- genes
# collapse duplicate symbols by max mean
if (anyDuplicated(genes)) {
  ex <- ex[!duplicated(genes), , drop = FALSE]
}
cat("TCGA expr:", nrow(ex), "genes x", ncol(ex), "samples; range", paste(round(range(ex, na.rm=TRUE),2), collapse=" to "), "\n")
saveRDS(ex, file.path(data_dir, "TCGA_CESC_expr_log2.rds"))

clin <- fread(clin_file, data.table = FALSE)
clin <- clin[clin$histology %in% c("Squamous", "Adeno"), , drop = FALSE]
clin <- clin[!duplicated(clin$sampleId), , drop = FALSE]
common <- intersect(clin$sampleId, colnames(ex))
cat("Matched samples:", length(common), "of clinical", nrow(clin), "\n")
clin <- clin[match(common, clin$sampleId), , drop = FALSE]
saveRDS(clin, file.path(data_dir, "TCGA_CESC_clinical.rds"))
fwrite(clin, file.path(data_dir, "TCGA_CESC_clinical.csv"))

# MP score and hallmark immune scores via ssGSEA
mp_present <- intersect(mp_genes, rownames(ex))
sets <- list(MP_Score = mp_present)
hallmark_sel <- c("HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_INTERFERON_ALPHA_RESPONSE",
                  "HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
                  "HALLMARK_IL6_JAK_STAT3_SIGNALING", "HALLMARK_COMPLEMENT",
                  "HALLMARK_ALLOGRAFT_REJECTION", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
                  "HALLMARK_HYPOXIA", "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
                  "HALLMARK_MTORC1_SIGNALING", "HALLMARK_GLYCOLYSIS")
hm <- msigdbr(species = "Homo sapiens", collection = "H")
for (s in hallmark_sel) {
  g <- unique(toupper(as.character(hm[["gene_symbol"]][as.character(hm[["gs_name"]]) == s])))
  g <- intersect(g, rownames(ex))
  if (length(g) >= 5) sets[[s]] <- g
}
cat("ssGSEA gene sets:", length(sets), "; MP genes used:", length(mp_present), "\n")
param <- ssgseaParam(exprData = ex[, common, drop = FALSE], geneSets = sets,
                       minSize = 5, maxSize = 5000, normalize = TRUE)
ss <- gsva(param, verbose = FALSE)
ss_df <- data.frame(sampleId = colnames(ss), t(ss), check.names = FALSE)
fwrite(ss_df, file.path(res_dir, "TCGA_CESC_ssGSEA_scores.csv"))
cat("Saved ssGSEA scores:", nrow(ss_df), "samples x", ncol(ss_df)-1, "scores\n")
# report MP score by histology
tmp <- merge(clin[, c("sampleId", "histology", "OS_time", "OS_event")], ss_df, by = "sampleId")
for (h in c("Squamous", "Adeno")) {
  d <- tmp[tmp$histology == h, ]
  cat(h, "n=", nrow(d), " MP score median:", round(median(d$MP_Score, na.rm=TRUE), 3), "\n")
}
cat("=== Done:", as.character(Sys.time()), "===\n")
sink()