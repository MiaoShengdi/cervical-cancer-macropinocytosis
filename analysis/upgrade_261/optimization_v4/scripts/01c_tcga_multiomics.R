# 01c_tcga_multiomics.R
# TCGA-CESC multi-omics attribution for ITGB1 / ARPC1B / ACTR2
suppressPackageStartupMessages({
  library(data.table)
  library(GSVA)
  library(miRBaseConverter)
})

v4 <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v4"
inp <- file.path(v4, "inputs")
tabdir <- file.path(v4, "01_tcga_multiomics", "tables"); dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)
figdir <- file.path(v4, "01_tcga_multiomics", "figures"); dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

targets <- c("ITGB1", "ARPC1B", "ACTR2")
short <- function(x) substr(x, 1, 12)
p_from_r <- function(r, n) {
  ifelse(is.na(r) | n < 4 | abs(r) >= 1, NA_real_, {
    t <- r * sqrt((n - 2) / (1 - r^2)); 2 * pt(-abs(t), df = n - 2)
  })
}

# ---------- expression ----------
expr_dt <- fread(file.path(inp, "HiSeqV2.gz"))
genes <- expr_dt[[1]]
expr <- as.matrix(expr_dt[, -1, with = FALSE]); rownames(expr) <- genes
samp_all <- colnames(expr)
samp_t <- samp_all[substr(samp_all, 14, 15) == "01"]
expr_t <- expr[, samp_t, drop = FALSE]
colnames(expr_t) <- short(colnames(expr_t))
cat("expression tumor samples:", ncol(expr_t), "\n")
target_expr <- data.table(sample12 = colnames(expr_t))
for (g in targets) target_expr[[g]] <- as.numeric(expr_t[g, ])

# ---------- clinical ----------
clin <- fread(file.path(inp, "CESC_clinicalMatrix"))
clin[, sample12 := short(sampleID)]
clin[, histology := fcase(
  histological_type == "Cervical Squamous Cell Carcinoma", "SCC",
  grepl("Adenocarcinoma", histological_type), "ADC",
  default = "Other"
)]
clin_t <- unique(clin[sample12 %in% target_expr$sample12], by = "sample12")
target_expr <- merge(target_expr, clin_t[, .(sample12, histological_type, histology, clinical_stage, age_at_initial_pathologic_diagnosis)], by = "sample12", all.x = TRUE)
cat("merged expression table rows:", nrow(target_expr), "\n")
cat("histology in tumor expression:", paste(names(table(target_expr$histology)), table(target_expr$histology), sep = "=", collapse = ", "), "\n")

# ---------- CNV ----------
cnv_thr <- fread(file.path(inp, "Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz"))
cnv_dat <- fread(file.path(inp, "Gistic2_CopyNumber_Gistic2_all_data_by_genes.gz"))
cnv_res <- list(); cnv_samples <- list()
for (g in targets) {
  # thresholded
  rt <- cnv_thr[`Gene Symbol` == g]
  if (nrow(rt) == 0) { cat("WARN no CNV thr", g, "\n"); next }
  vt <- as.numeric(rt[1, -1]); names(vt) <- short(colnames(rt)[-1])
  vt <- vt[names(vt) %in% target_expr$sample12]
  # continuous
  rd <- cnv_dat[`Gene Symbol` == g]
  vd <- as.numeric(rd[1, -1]); names(vd) <- short(colnames(rd)[-1])
  vd <- vd[names(vd) %in% target_expr$sample12]
  common <- intersect(names(vd), target_expr$sample12)
  y <- target_expr[match(common, sample12)][[g]]
  ct <- suppressWarnings(cor.test(vd[common], y, method = "spearman", exact = FALSE))
  cnv_samples[[g]] <- data.table(sample12 = common, cnv_cont = as.numeric(vd[common]), cnv_thr = as.numeric(vt[common]))
  cnv_res[[g]] <- data.table(
    target = g, n_cnv = length(common),
    amp_pct = 100 * mean(vt >= 1, na.rm = TRUE),
    gain_pct = 100 * mean(vt >= 1, na.rm = TRUE),
    loss_pct = 100 * mean(vt <= -1, na.rm = TRUE),
    deep_loss_pct = 100 * mean(vt == -2, na.rm = TRUE),
    cnv_expr_rho = unname(ct$estimate), cnv_expr_p = ct$p.value
  )
}
cnv_summary <- rbindlist(cnv_res)
cnv_summary[, cnv_expr_fdr := p.adjust(cnv_expr_p, method = "BH")]
fwrite(cnv_summary, file.path(tabdir, "table_CNV_summary.csv"))

# ---------- methylation ----------
probe_ann <- fread(file.path(tabdir, "methylation_probes_target.csv"))
beta_dt <- fread(file.path(tabdir, "methylation_target_probes_matrix.csv.gz"))
beta_ids <- beta_dt[[1]]
beta <- as.matrix(beta_dt[, -1, with = FALSE]); rownames(beta) <- beta_ids
samp_m <- colnames(beta)
samp_mt <- samp_m[substr(samp_m, 14, 15) == "01"]
beta <- beta[, samp_mt, drop = FALSE]; colnames(beta) <- short(colnames(beta))
cat("methylation tumor samples:", ncol(beta), "\n")
common_ms <- intersect(colnames(beta), target_expr$sample12)

meth_probe_res <- list(); meth_gene_res <- list(); meth_prom_mean <- list()
for (g in targets) {
  pr <- probe_ann[gene == g]
  if (nrow(pr) == 0) next
  pr <- pr[probe %in% rownames(beta)]
  yy <- target_expr[match(common_ms, sample12)][[g]]
  out <- rbindlist(lapply(seq_len(nrow(pr)), function(i) {
    v <- as.numeric(beta[pr$probe[i], common_ms])
    ok <- is.finite(v) & is.finite(yy)
    if (sum(ok) < 4 || sd(v[ok]) == 0) return(data.table(gene = g, probe = pr$probe[i], group = pr$group[i], is_promoter = pr$is_promoter[i], is_body = pr$is_body[i], n = sum(ok), rho = NA_real_, p = NA_real_))
    ct <- suppressWarnings(cor.test(v[ok], yy[ok], method = "spearman", exact = FALSE))
    data.table(gene = g, probe = pr$probe[i], group = pr$group[i], is_promoter = pr$is_promoter[i], is_body = pr$is_body[i],
               n = sum(ok), rho = unname(ct$estimate), p = ct$p.value)
  }))
  out[, fdr := p.adjust(p, method = "BH")]
  meth_probe_res[[g]] <- out
  # promoter mean beta per sample
  pp <- pr[is_promoter == TRUE]
  if (nrow(pp) > 0) {
    pm <- colMeans(beta[pp$probe, common_ms, drop = FALSE], na.rm = TRUE)
    ct <- suppressWarnings(cor.test(pm, yy, method = "spearman", exact = FALSE))
    meth_prom_mean[[g]] <- data.table(sample12 = common_ms, gene = g, promoter_beta = as.numeric(pm))
    meth_gene_res[[g]] <- data.table(gene = g, n_promoter_probes = nrow(pp), promoter_beta_rho = unname(ct$estimate),
                                      promoter_beta_p = ct$p.value,
                                      top_neg_probe = out[is_promoter == TRUE][which.min(rho), probe],
                                      top_neg_probe_rho = out[is_promoter == TRUE][which.min(rho), rho],
                                      top_neg_probe_fdr = out[is_promoter == TRUE][which.min(rho), fdr])
  }
}
meth_probe_all <- rbindlist(meth_probe_res)
meth_gene <- rbindlist(meth_gene_res)
meth_gene[, promoter_beta_fdr := p.adjust(promoter_beta_p, method = "BH")]
fwrite(meth_probe_all, file.path(tabdir, "table_methylation_probes_target.csv"))
fwrite(meth_gene, file.path(tabdir, "table_methylation_summary.csv"))
meth_prom_dt <- dcast(rbindlist(meth_prom_mean), sample12 ~ gene, value.var = "promoter_beta")

# ---------- miRNA ----------
mir_dt <- fread(file.path(inp, "miRNA_HiSeq_gene.gz"))
mir_ids <- mir_dt[[1]]
mir <- as.matrix(mir_dt[, -1, with = FALSE]); rownames(mir) <- mir_ids
samp_mi <- colnames(mir); samp_mit <- samp_mi[substr(samp_mi, 14, 15) == "01"]
mir <- mir[, samp_mit, drop = FALSE]; colnames(mir) <- short(colnames(mir))
common_mi <- intersect(colnames(mir), target_expr$sample12)
cat("miRNA tumor samples:", ncol(mir), "\n")
mir_res <- list()
for (g in targets) {
  y <- target_expr[match(common_mi, sample12)][[g]]
  X <- mir[, common_mi, drop = FALSE]
  n_ok <- rowSums(is.finite(X))
  sds <- apply(X, 1, function(v) sd(v, na.rm = TRUE))
  keep <- n_ok >= 100 & is.finite(sds) & sds > 0
  cat("miRNA", g, "tested:", sum(keep), "of", nrow(X), "\n")
  X <- X[keep, , drop = FALSE]
  rho <- apply(X, 1, function(v) suppressWarnings(cor(v, y, use = "pairwise.complete.obs", method = "spearman")))
  p <- suppressWarnings(p_from_r(rho, n_ok[keep]))
  d <- data.table(target = g, miRNA_id = rownames(X), n = n_ok[keep], rho = as.numeric(rho), p = as.numeric(p))
  d[, fdr := p.adjust(p, method = "BH")]
  mir_res[[g]] <- d
}
mir_all <- rbindlist(mir_res)
fwrite(mir_all, file.path(tabdir, "table_miRNA_target_cor_full.csv"))
# map top IDs to names (best effort)
top_ids <- unique(mir_all[order(p)][, head(.SD, 20), by = target]$miRNA_id)
map <- tryCatch({
  m <- miRNA_AccessionToName(top_ids, targetVersion = "v22")
  data.table(miRNA_id = top_ids, miRNA_name = m$TargetName)
}, error = function(e) data.table(miRNA_id = top_ids, miRNA_name = NA_character_))
mir_top <- merge(mir_all[rho < 0][order(target, p)][, head(.SD, 20), by = target], map, by = "miRNA_id", all.x = TRUE)
fwrite(mir_top, file.path(tabdir, "table_miRNA_target_top_negative.csv"))
mir_top_pos <- merge(mir_all[rho > 0][order(target, p)][, head(.SD, 20), by = target], map, by = "miRNA_id", all.x = TRUE)
fwrite(mir_top_pos, file.path(tabdir, "table_miRNA_target_top_positive.csv"))

# ---------- TME scores (ssGSEA) ----------
marker_sets <- list(
  Macrophage = c("CD68","CD163","CSF1R","MSR1","MARCO","C1QA","C1QB","C1QC","APOE","MRC1","ITGAM","CD14","FCGR3A","LILRB4","TREM2","SPP1"),
  CAF = c("COL1A1","COL1A2","COL3A1","DCN","LUM","FAP","PDGFRB","ACTA2","TAGLN","POSTN","COL5A1","COL6A1","COL6A2","COL6A3"),
  Endothelial = c("PECAM1","VWF","CDH5","KDR","ENG","CLDN5","ESAM","CD34","EMCN"),
  Tcell = c("CD3D","CD3E","CD2","CD8A","CD8B","CD4","GZMK","IL7R","TRAC"),
  Cytotoxic = c("GZMA","GZMB","PRF1","NKG7","GNLY","IFNG","KLRD1","KLRK1","FASLG")
)
marker_sets <- lapply(marker_sets, function(z) intersect(z, rownames(expr_t)))
cat("TME marker sizes:", paste(names(marker_sets), lengths(marker_sets), sep = "=", collapse = ", "), "\n")
gs <- tryCatch({
  par <- gsvaParam(expr_t, marker_sets, kcdf = "Gaussian", minSize = 5, maxSize = 500)
  gsva(par, verbose = FALSE)
}, error = function(e) {
  cat("gsvaParam failed, try old API:", conditionMessage(e), "\n")
  gsva(expr_t, marker_sets, method = "ssgsea", kcdf = "Gaussian", ssgsea.norm = TRUE, verbose = FALSE)
})
tme <- as.data.table(t(gs), keep.rownames = "sample12")
setnames(tme, setdiff(names(tme), "sample12"), paste0("TME_", setdiff(names(tme), "sample12")))
fwrite(tme, file.path(tabdir, "table_TME_scores.csv"))

# correlations target vs TME
tme_cor <- rbindlist(lapply(targets, function(g) {
  m <- merge(target_expr[, .(sample12, val = get(g))], tme, by = "sample12")
  rbindlist(lapply(setdiff(names(tme), "sample12"), function(s) {
    ct <- suppressWarnings(cor.test(m$val, m[[s]], method = "spearman", exact = FALSE))
    data.table(target = g, score = s, n = nrow(m), rho = unname(ct$estimate), p = ct$p.value)
  }))
}))
tme_cor[, fdr := p.adjust(p, method = "BH"), by = target]
fwrite(tme_cor, file.path(tabdir, "table_TME_target_cor.csv"))

# ---------- variance decomposition (CNV + promoter beta + TME macrophage/CAF) ----------
vd <- list(); vd_rows <- list()
for (g in targets) {
  d <- target_expr[, .(sample12, expr = get(g))]
  d <- merge(d, meth_prom_dt[, .(sample12, promoter_beta = get(g))], by = "sample12", all.x = TRUE)
  if (!is.null(cnv_samples[[g]])) d <- merge(d, cnv_samples[[g]][, .(sample12, cnv_cont)], by = "sample12", all.x = TRUE)
  d <- merge(d, tme, by = "sample12", all.x = TRUE)
  # use one representative TME score: Macrophage and CAF; if missing use available
  req <- c("expr", "cnv_cont", "promoter_beta", "TME_Macrophage", "TME_CAF")
  dc <- d[complete.cases(d[, ..req])]
  dc[, expr_z := scale(expr)[,1]]
  r2 <- function(f) summary(lm(f, data = dc))$r.squared
  full <- lm(expr_z ~ cnv_cont + promoter_beta + TME_Macrophage + TME_CAF, data = dc)
  full_r2 <- summary(full)$r.squared; adj <- summary(full)$adj.r.squared
  blocks <- c("cnv_cont", "promoter_beta", "TME_Macrophage", "TME_CAF")
  rows <- lapply(blocks, function(b) {
    uni <- summary(lm(as.formula(paste("expr_z ~", b)), data = dc))$r.squared
    no_b <- summary(lm(as.formula(paste("expr_z ~", paste(setdiff(blocks, b), collapse = " + "))), data = dc))$r.squared
    data.table(target = g, block = b, n = nrow(dc), univariate_R2 = uni, partial_R2 = full_r2 - no_b,
               full_model_R2 = full_r2, full_model_adj_R2 = adj)
  })
  vd_rows[[g]] <- rbindlist(rows)
}
vd_all <- rbindlist(vd_rows)
fwrite(vd_all, file.path(tabdir, "table_multiomics_variance_decomposition.csv"))

# ---------- sample-level feature table for plotting ----------
feat <- copy(target_expr[, .(sample12, histology, ITGB1, ARPC1B, ACTR2)])
for (g in targets) {
  if (!is.null(cnv_samples[[g]])) {
    cc <- copy(cnv_samples[[g]][, .(sample12, cnv_cont)])
    setnames(cc, "cnv_cont", paste0("cnv_", g))
    feat <- merge(feat, cc, by = "sample12", all.x = TRUE)
  }
  if (g %in% names(meth_prom_dt)) {
    mm <- copy(meth_prom_dt[, .(sample12, promoter_beta = get(g))])
    setnames(mm, "promoter_beta", paste0("promoter_beta_", g))
    feat <- merge(feat, mm, by = "sample12", all.x = TRUE)
  }
}
feat <- merge(feat, tme, by = "sample12", all.x = TRUE)
fwrite(feat, file.path(tabdir, "table_sample_level_features.csv"))

# ---------- summary ----------
summ <- rbindlist(lapply(targets, function(g) {
  cn <- cnv_summary[target == g]
  me <- meth_gene[gene == g]
  tp <- mir_top[target == g][which.min(p)]
  tm <- tme_cor[target == g]
  mn <- mir_top[target == g]
  if (nrow(mn) == 0) mn <- data.table(miRNA_id = NA_character_, miRNA_name = NA_character_, rho = NA_real_, fdr = NA_real_)
  tn <- mir_all[target == g & rho < 0][order(rho)][1]
  tn_name <- map[miRNA_id == tn$miRNA_id]$miRNA_name
  if (length(tn_name) == 0) tn_name <- NA_character_
  data.table(
    target = g,
    n_expr = sum(is.finite(target_expr[[g]])),
    cnv_n = cn$n_cnv, amp_pct = cn$amp_pct, loss_pct = cn$loss_pct, deep_loss_pct = cn$deep_loss_pct,
    cnv_rho = cn$cnv_expr_rho, cnv_p = cn$cnv_expr_p,
    promoter_probes = me$n_promoter_probes, promoter_beta_rho = me$promoter_beta_rho,
    promoter_beta_p = me$promoter_beta_p,
    top_neg_probe = me$top_neg_probe, top_neg_probe_rho = me$top_neg_probe_rho,
    top_neg_miRNA = tn$miRNA_id,
    top_neg_miRNA_name = tn_name,
    top_neg_miRNA_rho = tn$rho,
    top_neg_miRNA_fdr = tn$fdr,
    TME_macrophage_rho = tm[score == "TME_Macrophage"]$rho,
    TME_macrophage_fdr = tm[score == "TME_Macrophage"]$fdr,
    TME_CAF_rho = tm[score == "TME_CAF"]$rho,
    TME_CAF_fdr = tm[score == "TME_CAF"]$fdr,
    TME_endothelial_rho = tm[score == "TME_Endothelial"]$rho,
    TME_endothelial_fdr = tm[score == "TME_Endothelial"]$fdr,
    full_model_R2 = vd_all[target == g][1]$full_model_R2,
    full_model_adj_R2 = vd_all[target == g][1]$full_model_adj_R2
  )
}))
fwrite(summ, file.path(tabdir, "table_target_multiomics_summary.csv"))
cat("\n=== SUMMARY ===\n"); print(summ)
cat("Done.\n")