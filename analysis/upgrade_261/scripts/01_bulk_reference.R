# 01_bulk_reference.R
# Reference-style merged-cohort sensitivity analysis + QC/PCA/volcano/heatmap.
# Primary inference remains per-cohort limma + fixed-effect meta.
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(sva)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
})

root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
proj <- file.path(root, "多组学整合_巨胞饮")
out_root <- file.path(proj, "upgrade_261", "01_bulk_reference")
res_dir <- file.path(out_root, "results"); dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
fig_dir <- file.path(out_root, "figures"); dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
log_dir <- file.path(proj, "upgrade_261", "logs")

sink(file.path(log_dir, "01_bulk_reference.log"), split = TRUE)
cat("=== Bulk reference-style analysis:", as.character(Sys.time()), "===\n")

mp_genes <- unique(toupper(trimws(readLines(file.path(root, "巨胞饮相关基因列表.txt"), warn = FALSE))))
mp_genes <- mp_genes[mp_genes != ""]
candidates <- c("ITGB1", "ARPC1B", "ACTR2")

read_geo <- function(gse) {
  gfile <- ifelse(gse == "GSE39001", "GSE39001_GPL201", gse)
  expr <- fread(file.path(proj, "data", "processed", paste0(gfile, "_symbol_expr.csv")), data.table = FALSE)
  rownames(expr) <- expr[[1]]; expr <- expr[, -1, drop = FALSE]
  meta <- fread(file.path(proj, "data", "processed", paste0(gfile, "_metadata.csv")), data.table = FALSE)
  list(expr = expr, meta = meta)
}

make_merged <- function(gse_vec, subtype, out_tag) {
  cat("\n=== Merged analysis:", subtype, "===\n")
  cat("Cohorts:", paste(gse_vec, collapse = ", "), "\n")
  mat_list <- list(); meta_list <- list(); na_imputed_total <- 0
  for (gse in gse_vec) {
    x <- read_geo(gse)
    meta <- x$meta
    keep <- meta$group %in% c(subtype, "Normal") & meta$GSM %in% colnames(x$expr)
    meta <- meta[keep, , drop = FALSE]
    meta$Project <- gse
    meta$Type <- factor(ifelse(meta$group == "Normal", "Normal", "Tumor"), levels = c("Normal", "Tumor"))
    meta <- meta[, c("GSM", "group", "Project", "Type")]
    cols <- meta$GSM
    mat <- as.matrix(x$expr[, cols, drop = FALSE]); storage.mode(mat) <- "numeric"
    # within-cohort median imputation for sporadic missing probes (GSE6473)
    na_n <- sum(is.na(mat))
    if (na_n > 0) {
      all_na <- rowSums(!is.na(mat)) == 0
      if (any(all_na)) mat <- mat[!all_na, , drop = FALSE]
      for (i in which(rowSums(is.na(mat)) > 0)) {
        v <- mat[i, ]; v[is.na(v)] <- median(v, na.rm = TRUE); mat[i, ] <- v
      }
      na_imputed_total <- na_imputed_total + na_n
      cat(sprintf("  %s: imputed %d missing values by within-cohort gene median\n", gse, na_n))
    }
    # per-cohort quantile normalization
    mat <- normalizeBetweenArrays(mat)
    colnames(mat) <- paste(gse, cols, sep = "_")
    rownames(meta) <- colnames(mat)
    mat_list[[gse]] <- mat
    meta_list[[gse]] <- meta
    cat(sprintf("  %s: %d samples (%d Tumor / %d Normal), %d genes\n",
                gse, ncol(mat), sum(meta$Type == "Tumor"), sum(meta$Type == "Normal"), nrow(mat)))
  }
  common <- Reduce(intersect, lapply(mat_list, rownames))
  cat("Common genes:", length(common), "\n")
  pre <- do.call(cbind, lapply(mat_list, function(m) m[common, , drop = FALSE]))
  meta_all <- do.call(rbind, lapply(meta_list, function(m) m))
  meta_all$key <- paste(meta_all$Project, meta_all$GSM, sep = "_")
  meta_all <- meta_all[match(colnames(pre), meta_all$key), , drop = FALSE]
  rownames(meta_all) <- colnames(pre)
  cat("meta_all dim:", paste(dim(meta_all), collapse=" x "), " Type class:", class(meta_all$Type), "\n")
  print(table(meta_all$Type, meta_all$Project, useNA = "ifany"))
  cat("head rownames meta:", paste(head(rownames(meta_all)), collapse=","), "\n")
  cat("head colnames pre:", paste(head(colnames(pre)), collapse=","), "\n")
  meta_all$Type <- factor(as.character(meta_all$Type), levels = c("Normal", "Tumor"))
  batch <- factor(as.character(meta_all$Project))
  mod <- model.matrix(~ Type, data = meta_all)
  post <- ComBat(dat = pre, batch = batch, mod = mod, par.prior = TRUE)
  cat("ComBat done. pre range:", range(pre), " post range:", range(post), "\n")

  # save matrices
  fwrite(data.frame(gene = rownames(pre), pre, check.names = FALSE),
         file.path(res_dir, paste0(out_tag, "_preNorm.csv.gz")))
  fwrite(data.frame(gene = rownames(post), post, check.names = FALSE),
         file.path(res_dir, paste0(out_tag, "_ComBat.csv.gz")))
  fwrite(meta_all, file.path(res_dir, paste0(out_tag, "_sample_metadata.csv")))
  saveRDS(list(pre = pre, post = post, meta = meta_all), file.path(res_dir, paste0(out_tag, "_merged.rds")))

  # Boxplot before/after (sample-level)
  plot_box <- function(mat, title, file_tag) {
    df <- as.data.frame(t(mat)); df$Sample <- rownames(df); df$Project <- meta_all[rownames(df), "Project"]
    long <- melt(df, id.vars = c("Sample", "Project"), variable.name = "Gene", value.name = "Expression")
    agg <- aggregate(Expression ~ Sample + Project, data = long, FUN = median)
    p <- ggplot(agg, aes(x = Sample, y = Expression, fill = Project)) +
      geom_boxplot(outlier.shape = NA, width = 0.7, linewidth = 0.25) +
      scale_fill_brewer(palette = "Set2") +
      labs(title = title, x = "Sample", y = "Expression (log2)") +
      theme_bw(base_size = 10) +
      theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
            plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "right")
    ggsave(file.path(fig_dir, paste0(file_tag, ".pdf")), p, width = 9, height = 4.5)
    ggsave(file.path(fig_dir, paste0(file_tag, ".png")), p, width = 9, height = 4.5, dpi = 300)
  }
  # Use per-sample median across genes (aggregate is slow on full long matrix; compute directly)
  for (nm in c("pre", "post")) {
    mat <- if (nm == "pre") pre else post
    med <- data.frame(Sample = colnames(mat), Expression = apply(mat, 2, median, na.rm = TRUE),
                      Project = meta_all[colnames(mat), "Project"])
    p <- ggplot(med, aes(x = Sample, y = Expression, fill = Project)) +
      geom_col(width = 0.8) +
      scale_fill_brewer(palette = "Set2") +
      labs(title = ifelse(nm == "pre", "Before ComBat", "After ComBat"), x = "Sample", y = "Median expression (log2)") +
      theme_bw(base_size = 10) +
      theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
            plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "right")
    ggsave(file.path(fig_dir, paste0(out_tag, "_boxplot_", nm, ".pdf")), p, width = 9, height = 4.5)
    ggsave(file.path(fig_dir, paste0(out_tag, "_boxplot_", nm, ".png")), p, width = 9, height = 4.5, dpi = 300)
  }

  # PCA before/after
  plot_pca <- function(mat, title, file_tag) {
    pca <- prcomp(t(mat), center = TRUE, scale. = FALSE)
    ve <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
    df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                     Project = meta_all[rownames(pca$x), "Project"],
                     Type = meta_all[rownames(pca$x), "Type"])
    p <- ggplot(df, aes(PC1, PC2, color = Project, shape = Type)) +
      geom_point(size = 2.5, alpha = 0.85) +
      stat_ellipse(aes(group = Project), type = "norm", level = 0.95, linewidth = 0.35, alpha = 0.25, show.legend = FALSE) +
      scale_color_brewer(palette = "Set2") +
      labs(title = title, x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)")) +
      theme_bw(base_size = 10) +
      theme(panel.grid = element_blank(), plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "right")
    ggsave(file.path(fig_dir, paste0(file_tag, ".pdf")), p, width = 6.5, height = 4.8)
    ggsave(file.path(fig_dir, paste0(file_tag, ".png")), p, width = 6.5, height = 4.8, dpi = 300)
  }
  plot_pca(pre, "PCA before ComBat", paste0(out_tag, "_PCA_pre"))
  plot_pca(post, "PCA after ComBat", paste0(out_tag, "_PCA_post"))

  # limma on merged ComBat matrix
  type <- factor(meta_all$Type, levels = c("Normal", "Tumor"))
  design <- model.matrix(~ 0 + type); colnames(design) <- c("Normal", "Tumor")
  fit <- lmFit(post, design)
  cm <- makeContrasts(Tumor - Normal, levels = design)
  fit2 <- eBayes(contrasts.fit(fit, cm))
  tt <- topTable(fit2, coef = 1, number = Inf, sort.by = "none")
  tt$gene <- rownames(tt)
  tt <- tt[, c("gene", setdiff(colnames(tt), "gene"))]
  fwrite(tt, file.path(res_dir, paste0(out_tag, "_limma_all.csv")))
  fwrite(tt, file.path(res_dir, paste0(out_tag, "_all.txt")), sep = "\t", quote = FALSE, row.names = FALSE)
  sig <- tt[abs(tt$logFC) > 0.585 & tt$adj.P.Val < 0.05, ]
  fwrite(sig, file.path(res_dir, paste0(out_tag, "_limma_diff.csv")))
  fwrite(sig, file.path(res_dir, paste0(out_tag, "_diff.txt")), sep = "\t", quote = FALSE, row.names = FALSE)
  gene_exp <- post[rownames(sig), , drop = FALSE]
  colnames(gene_exp) <- paste(colnames(gene_exp), meta_all[colnames(gene_exp), "Type"], sep = "_")
  fwrite(data.frame(id = rownames(gene_exp), gene_exp, check.names = FALSE),
         file.path(res_dir, paste0(out_tag, "_diffGeneExp.txt")), sep = "\t", quote = FALSE, row.names = FALSE)
  cat("Merged limma DEGs:", nrow(sig), " (up:", sum(sig$logFC > 0), ", down:", sum(sig$logFC < 0), ")\n")

  # 110 MP gene subset
  mp_tab <- tt[tt$gene %in% mp_genes, ]
  fwrite(mp_tab, file.path(res_dir, paste0(out_tag, "_limma_110MP.csv")))
  cat("110 MP genes tested:", nrow(mp_tab), "; in candidates:\n")
  print(tt[tt$gene %in% candidates, ])

  # Volcano
  plot_vol <- function(d, title, file_tag, highlight = TRUE) {
    d$neglogP <- -log10(pmax(d$P.Value, 1e-300))
    d$sig <- ifelse(d$adj.P.Val < 0.05 & d$logFC > 0.585, "Up (adj.P<0.05)",
                    ifelse(d$adj.P.Val < 0.05 & d$logFC < -0.585, "Down (adj.P<0.05)", "NS"))
    d$sig <- factor(d$sig, levels = c("Up (adj.P<0.05)", "Down (adj.P<0.05)", "NS"))
    lab <- d[d$adj.P.Val < 0.05 & abs(d$logFC) > 0.585, ]
    if (nrow(lab) > 25) lab <- lab[order(lab$adj.P.Val), ][1:25, ]
    cand <- d[d$gene %in% candidates, ]
    p <- ggplot(d, aes(logFC, neglogP, color = sig)) +
      geom_point(size = 1.8, alpha = 0.75) +
      scale_color_manual(values = c("Up (adj.P<0.05)" = "#B2182B", "Down (adj.P<0.05)" = "#2166AC", "NS" = "grey70")) +
      geom_vline(xintercept = c(-0.585, 0.585), linetype = 2, linewidth = 0.35, color = "grey45") +
      geom_hline(yintercept = -log10(0.05), linetype = 2, linewidth = 0.35, color = "grey45") +
      geom_text_repel(data = lab, aes(label = gene), size = 2.6, max.overlaps = 30, show.legend = FALSE) +
      geom_point(data = cand, color = "black", size = 3.2, shape = 21, fill = "gold", stroke = 0.7) +
      geom_text_repel(data = cand, aes(label = gene), color = "black", size = 3.2, fontface = "bold", max.overlaps = 20, show.legend = FALSE) +
      labs(title = title, x = "limma log2 fold change (Tumor vs Normal)", y = "-log10(P value)") +
      theme_bw(base_size = 10) +
      theme(panel.grid = element_blank(), plot.title = element_text(hjust = 0.5, face = "bold"),
            legend.position = "bottom", legend.title = element_blank())
    ggsave(file.path(fig_dir, paste0(file_tag, ".pdf")), p, width = 6.4, height = 4.9)
    ggsave(file.path(fig_dir, paste0(file_tag, ".png")), p, width = 6.4, height = 4.9, dpi = 300)
  }
  plot_vol(tt, paste0("Reference-style merged limma: ", subtype), paste0(out_tag, "_volcano"))

  # Heatmap top 50 up/down
  up <- sig[sig$logFC > 0, ]; down <- sig[sig$logFC < 0, ]
  up <- up[order(up$adj.P.Val), ]; down <- down[order(down$adj.P.Val), ]
  hm_genes <- unique(c(head(up$gene, 50), head(down$gene, 50)))
  if (length(hm_genes) < 2) hm_genes <- head(rownames(post), 50)
  ann <- data.frame(Project = meta_all$Project, Type = meta_all$Type, row.names = colnames(post))
  pdf(file.path(fig_dir, paste0(out_tag, "_heatmap_top50.pdf")), width = 9.5, height = 7.5)
  pheatmap(post[hm_genes, , drop = FALSE],
           annotation_col = ann,
           color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
           cluster_cols = FALSE, cluster_rows = TRUE, show_colnames = FALSE,
           scale = "row", fontsize = 8, fontsize_row = 5.5,
           main = paste0("Top ", length(hm_genes), " DEGs (", subtype, ", ComBat merged)"))
  dev.off()
  # png version via pheatmap silent not easy; use pdf -> png later with pdftoppm if available

  # summary
  meta_primary <- fread(file.path(proj, "results", ifelse(subtype == "CSCC", "GEO_CSCC_meta_110MP.csv", "GEO_ADC_meta_110MP.csv")), data.table = FALSE)
  cmp <- merge(mp_tab[, c("gene", "logFC", "P.Value", "adj.P.Val")],
               meta_primary[, c("gene", "meta_logFC", "meta_P", "FDR_meta")], by = "gene", all = FALSE)
  cmp <- cmp[is.finite(cmp$logFC) & is.finite(cmp$meta_logFC), ]
  conc <- if (nrow(cmp) > 0) mean(sign(cmp$logFC) == sign(cmp$meta_logFC)) else NA
  summary_row <- data.frame(subtype = subtype, cohorts = paste(gse_vec, collapse = ";"),
                            n_samples = ncol(post), n_tumor = sum(meta_all$Type == "Tumor"),
                            n_normal = sum(meta_all$Type == "Normal"),
                            n_common_genes = nrow(post), n_DEG = nrow(sig),
                            n_NA_imputed = na_imputed_total,
                            n_DEG_up = sum(sig$logFC > 0), n_DEG_down = sum(sig$logFC < 0),
                            n_110MP_tested = nrow(mp_tab), direction_concordance_with_meta = conc,
                            ITGB1_logFC = tt$logFC[tt$gene == "ITGB1"][1], ITGB1_adjP = tt$adj.P.Val[tt$gene == "ITGB1"][1],
                            ARPC1B_logFC = tt$logFC[tt$gene == "ARPC1B"][1], ARPC1B_adjP = tt$adj.P.Val[tt$gene == "ARPC1B"][1],
                            ACTR2_logFC = tt$logFC[tt$gene == "ACTR2"][1], ACTR2_adjP = tt$adj.P.Val[tt$gene == "ACTR2"][1],
                            stringsAsFactors = FALSE)
  fwrite(cmp, file.path(res_dir, paste0(out_tag, "_110MP_vs_meta.csv")))
  summary_row
}

sum_cscc <- make_merged(c("GSE39001", "GSE9750", "GSE7803", "GSE6473"), "CSCC", "CSCC")
sum_adc <- make_merged(c("GSE39001", "GSE6473"), "ADC", "ADC")
summary_all <- rbind(sum_cscc, sum_adc)
fwrite(summary_all, file.path(res_dir, "bulk_reference_style_summary.csv"))
cat("\nSummary:\n"); print(summary_all)

# meta volcano replot in similar style
plot_meta_volcano <- function(file, subtype, out_tag) {
  d <- fread(file, data.table = FALSE)
  d$neglogP <- -log10(pmax(d$meta_P, 1e-300))
  d$sig <- ifelse(d$FDR_meta < 0.1 & d$meta_logFC > 0.25, "FDR<0.1 up",
                  ifelse(d$FDR_meta < 0.1 & d$meta_logFC < -0.25, "FDR<0.1 down",
                         ifelse(d$meta_P < 0.05, "P<0.05", "NS")))
  d$sig <- factor(d$sig, levels = c("FDR<0.1 up", "FDR<0.1 down", "P<0.05", "NS"))
  lab <- d[d$FDR_meta < 0.1 | d$meta_P < 0.01, ]
  cand <- d[d$gene %in% candidates, ]
  p <- ggplot(d, aes(meta_logFC, neglogP, color = sig)) +
    geom_point(size = 1.9, alpha = 0.8) +
    scale_color_manual(values = c("FDR<0.1 up" = "#B2182B", "FDR<0.1 down" = "#2166AC", "P<0.05" = "#EF8A62", "NS" = "grey70")) +
    geom_vline(xintercept = c(-0.25, 0.25), linetype = 2, linewidth = 0.35, color = "grey45") +
    geom_hline(yintercept = -log10(0.05), linetype = 2, linewidth = 0.35, color = "grey45") +
    geom_text_repel(data = lab, aes(label = gene), size = 2.6, max.overlaps = 30, show.legend = FALSE) +
    geom_point(data = cand, color = "black", size = 3.2, shape = 21, fill = "gold", stroke = 0.7) +
    geom_text_repel(data = cand, aes(label = gene), color = "black", size = 3.2, fontface = "bold", max.overlaps = 20, show.legend = FALSE) +
    labs(title = paste0("GEO meta-analysis: ", subtype, " (110 macropinocytosis genes)"),
         x = "Meta log2 fold change (Tumor vs Normal)", y = "-log10(meta P)") +
    theme_bw(base_size = 10) +
    theme(panel.grid = element_blank(), plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "bottom", legend.title = element_blank())
  ggsave(file.path(fig_dir, paste0(out_tag, ".pdf")), p, width = 6.4, height = 4.9)
  ggsave(file.path(fig_dir, paste0(out_tag, ".png")), p, width = 6.4, height = 4.9, dpi = 300)
}
plot_meta_volcano(file.path(proj, "results", "GEO_CSCC_meta_110MP.csv"), "CSCC", "CSCC_meta_volcano")
plot_meta_volcano(file.path(proj, "results", "GEO_ADC_meta_110MP.csv"), "ADC", "ADC_meta_volcano")

cat("\n=== Bulk analysis done:", as.character(Sys.time()), "===\n")
sink()