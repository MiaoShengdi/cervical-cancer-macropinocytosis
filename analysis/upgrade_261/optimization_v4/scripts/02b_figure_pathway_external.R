# 02b_figure_pathway_external.R: restyled FigV4_2 pathway/OS Cox/GSE63514 validation
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(scales)
})
v4 <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v4"
source(file.path(v4, "scripts", "00_plot_style.R"), encoding = "UTF-8")
figdir <- file.path(v4, "02_pathway_tf", "figures"); dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
targets <- c("ITGB1", "ARPC1B", "ACTR2")
pal <- pal_target

clean_path <- function(x) {
  out <- sub("^(HALLMARK_|KEGG_|PID_|REACTOME_|BIOCARTA_|ASTIER_|KANAI_|MP110_|Adhesion_|MOD_)", "", x)
  out <- gsub("_", " ", out)
  out <- tools::toTitleCase(tolower(out))
  out <- gsub("\\bTgf\\b", "TGF", out); out <- gsub("\\bEcm\\b", "ECM", out)
  out <- gsub("\\bIl6\\b", "IL6", out); out <- gsub("\\bJak\\b", "JAK", out)
  out <- gsub("\\bStat3\\b", "STAT3", out); out <- gsub("\\bYap\\b", "YAP", out); out <- gsub("\\bTaz\\b", "TAZ", out)
  out <- gsub("Avb3", "alphaVbeta3", out)
  out <- gsub("\\bOf\\b", "of", out); out <- gsub("\\bAnd\\b", "and", out); out <- gsub("\\bTo\\b", "to", out)
  out <- sub("^Integrin1 Pathway$", "Integrin-1 pathway", out)
  out <- sub("^AlphaVbeta3 Integrin Pathway$", "alphaVbeta3 integrin", out)
  out <- sub("^AlphaVbeta3 Integrin$", "alphaVbeta3 integrin", out)
  out <- sub("^Macropinocytosis$", "MP110 program", out)
  out <- sub("^Machinery$", "Adhesion machinery", out)
  out
}

# ---- A: TCGA target-pathway correlations (leave-target-out), sequential blue tiles ----
cor <- fread(file.path(v4, "02_pathway_tf", "tables", "table_pathway_target_cor.csv"))
sel <- c("KEGG_FOCAL_ADHESION", "PID_INTEGRIN1_PATHWAY", "PID_AVB3_INTEGRIN_PATHWAY",
         "KEGG_REGULATION_OF_ACTIN_CYTOSKELETON", "KEGG_ECM_RECEPTOR_INTERACTION",
         "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_TGF_BETA_SIGNALING",
         "HALLMARK_IL6_JAK_STAT3_SIGNALING", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
         "MP110_macropinocytosis", "Adhesion_machinery")
ca <- cor[pathway %in% sel]
ca[, pathway_lab := clean_path(pathway)]
ord <- ca[target == "ITGB1"][order(rho_loo)]$pathway_lab
ca[, pathway_lab := factor(pathway_lab, levels = ord)]
ca[, target := factor(target, levels = targets)]
ca[, star := fifelse(fdr_loo < 0.001, "***", fifelse(fdr_loo < 0.01, "**", fifelse(fdr_loo < 0.05, "*", "")))]
ca[, lab_col := fifelse(rho_loo > 0.52, "light", "dark")]
pA <- ggplot(ca, aes(target, pathway_lab)) +
  geom_tile(aes(fill = rho_loo), colour = "white", linewidth = 0.55) +
  geom_text(aes(label = sprintf("%.2f%s", rho_loo, star), colour = lab_col), size = 2.2) +
  scale_fill_gradientn(colours = seq_blue, name = "Spearman rho\n(leave-target-out)") +
  scale_colour_manual(values = c(dark = "grey10", light = "white"), guide = "none") +
  labs(x = NULL, y = NULL, title = "Target–pathway coupling") +
  theme_pub(base_size = 8, legend_position = "right") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 7.4),
        axis.text.y = element_text(size = 7.1),
        plot.title = element_text(size = 8.7)) +
  guides(fill = guide_colourbar(barheight = unit(1.45, "cm"), barwidth = unit(0.22, "cm"),
                                title.vjust = 0.8))

# ---- B: TCGA OS Cox forest (All CESC, adjusted for age/stage/grade/histology) ----
cox <- fread(file.path(v4, "02_pathway_tf", "tables", "table_pathway_os_cox.csv"))
co <- cox[subgroup == "All_CESC_adj_histology"][order(P)][1:10]
co[, pathway_lab := clean_path(pathway)]
co[, pathway_lab := factor(pathway_lab, levels = rev(pathway_lab))]
co[, sig := fdr < 0.05]
pB <- ggplot(co, aes(HR, pathway_lab)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "grey55") +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), orientation = "y", width = 0.16,
                linewidth = 0.38, colour = "grey35") +
  geom_point(aes(colour = sig, shape = sig), size = 1.9, stroke = 0.55, fill = "white") +
  geom_text(aes(x = CI_high, label = sprintf("FDR %s", fmt_p(fdr))), hjust = -0.12,
            size = 2.1, colour = "grey25") +
  scale_colour_manual(values = c(`TRUE` = "#0072B2", `FALSE` = "grey45"), guide = "none") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") +
  scale_x_log10(limits = c(0.85, 4.6), breaks = c(1, 1.5, 2, 3, 4),
                expand = expansion(mult = c(0.03, 0.03))) +
  labs(x = "HR per SD (95% CI), overall survival", y = NULL, title = "Overall survival (adjusted)") +
  theme_pub(base_size = 8) +
  theme(plot.margin = margin(4, 10, 3, 3), axis.text.y = element_text(size = 7.1))

# ---- C: GSE63514 target expression across progression stages ----
meta <- fread(file.path(v4, "04_external_validation", "tables", "GSE63514_sample_metadata.csv"))
ex <- fread(file.path(v4, "04_external_validation", "data", "GSE63514_gene_expr.csv.gz"))
ex <- ex[gene %in% targets]
long <- melt(ex, id.vars = "gene", variable.name = "sample_id", value.name = "expr")
long <- merge(long, meta[, .(sample_id, group)], by = "sample_id")
long[, group := factor(group, levels = c("Normal", "CIN1", "CIN2", "CIN3", "Cancer"))]
st <- fread(file.path(v4, "04_external_validation", "tables", "table_GSE63514_target_stage.csv"))
st1 <- unique(st[, .(target, kruskal_P, trend_rho, trend_P, cancer_vs_normal_log2FC, cancer_vs_normal_wilcox_P)])
st1[, facet_lab := sprintf("%s\nrho %.2f | d %.2f", target, trend_rho, cancer_vs_normal_log2FC)]
st1[, target := factor(target, levels = targets)]
long <- merge(long, st1[, .(gene = target, facet_lab)], by = "gene")
long[, target := factor(gene, levels = targets)]
long[, facet_lab := factor(facet_lab, levels = st1[order(target)]$facet_lab)]
pC <- ggplot(long, aes(group, expr, fill = target, colour = target)) +
  geom_boxplot(outlier.shape = NA, width = 0.58, linewidth = 0.32, alpha = 0.20,
               colour = "grey20", show.legend = FALSE) +
  geom_jitter(width = 0.15, size = 0.32, alpha = 0.42, stroke = 0, show.legend = FALSE) +
  facet_wrap(~facet_lab, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = pal, guide = "none") +
  scale_colour_manual(values = pal, guide = "none") +
  labs(x = NULL, y = expression(log[2]~"expression (GC-RMA)"), title = "GSE63514 progression cohort") +
  theme_pub(base_size = 8) +
  theme(panel.spacing.x = unit(4, "pt"),
        strip.text = element_text(face = "bold", size = 7.0, hjust = 0, lineheight = 1.0),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 6.2),
        axis.text.y = element_text(size = 6.9))

# ---- D: cross-cohort concordance ----
cv <- fread(file.path(v4, "04_external_validation", "tables", "table_GSE63514_vs_TCGA_pathway_cor.csv"))
conc <- fread(file.path(v4, "04_external_validation", "tables", "table_GSE63514_vs_TCGA_concordance.csv"))
cv[, target := factor(target, levels = targets)]
ann <- conc[, .(target = factor(target, levels = targets), lab = sprintf("%.2f", pearson_r))]
lab_d <- paste0("Pearson r: ITGB1 ", ann[target == "ITGB1"]$lab,
                " | ARPC1B ", ann[target == "ARPC1B"]$lab,
                " | ACTR2 ", ann[target == "ACTR2"]$lab,
                "\nSign concordance: 90% | 95% | 100%")
pD <- ggplot(cv, aes(tcga_rho_loo, gse_rho, colour = target)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey75") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey75") +
  geom_point(size = 1.0, alpha = 0.72, stroke = 0) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.42, formula = y ~ x, colour = "grey25") +
  facet_wrap(~target, nrow = 1) +
  scale_colour_manual(values = pal, guide = "none") +
  labs(x = "TCGA-CESC Spearman rho (leave-target-out)",
       y = "GSE63514 Spearman rho", title = "Cross-cohort concordance", subtitle = lab_d) +
  theme_pub(base_size = 8) +
  theme(panel.spacing.x = unit(4, "pt"),
        strip.text = element_text(face = "bold", hjust = 0),
        plot.subtitle = element_text(size = 6.7, lineheight = 1.05))

fig <- (pA | pB) / (pC | pD) +
  plot_layout(heights = c(1.18, 1), widths = c(1.08, 1.12)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 10))
base <- file.path(figdir, "FigV4_2_pathway_external_validation")
save_fig(fig, base, width = 8.8, height = 7.7, dpi = 300)
cat("saved:", base, "\n")