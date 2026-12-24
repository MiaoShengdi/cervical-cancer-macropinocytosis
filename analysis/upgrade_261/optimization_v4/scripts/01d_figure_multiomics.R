# 01d_figure_multiomics.R: restyled multi-omics attribution figure (PDF/PNG/300 dpi TIF)
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(scales)
})
v4 <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v4"
source(file.path(v4, "scripts", "00_plot_style.R"), encoding = "UTF-8")
tabdir <- file.path(v4, "01_tcga_multiomics", "tables")
figdir <- file.path(v4, "01_tcga_multiomics", "figures")
feat <- fread(file.path(tabdir, "table_sample_level_features.csv"))
cnv <- fread(file.path(tabdir, "table_CNV_summary.csv"))
meth <- fread(file.path(tabdir, "table_methylation_summary.csv"))
tme <- fread(file.path(tabdir, "table_TME_target_cor.csv"))
vd <- fread(file.path(tabdir, "table_multiomics_variance_decomposition.csv"))
targets <- c("ITGB1", "ARPC1B", "ACTR2")
pal <- pal_target

# ---- A: CNV vs expression ----
cnv_long <- rbindlist(lapply(targets, function(g) feat[!is.na(get(paste0("cnv_", g))) & is.finite(get(g)),
  .(target = g, x = get(paste0("cnv_", g)), y = get(g))]))
cnv_long[, target := factor(target, levels = targets)]
ann_cnv <- cnv[, .(target = factor(target, levels = targets),
  lab = sprintf("rho = %.2f\nP = %s", cnv_expr_rho, fmt_p(cnv_expr_p)))]
pA <- ggplot(cnv_long, aes(x, y, colour = target)) +
  geom_point(size = 0.45, alpha = 0.42, stroke = 0) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.42, linetype = "solid") +
  geom_text(data = ann_cnv, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = -0.08, vjust = 1.25, size = 2.35, lineheight = 0.92, colour = "grey10") +
  facet_wrap(~target, scales = "free", nrow = 1) +
  scale_colour_manual(values = pal, guide = "none") +
  labs(x = "GISTIC2 copy-number value", y = expression(log[2]~"expression"), title = "Copy-number alteration") +
  theme_pub(base_size = 8) +
  theme(panel.spacing.x = unit(5, "pt"), strip.text = element_text(face = "bold", hjust = 0))

# ---- B: promoter methylation vs expression ----
meth_long <- rbindlist(lapply(targets, function(g) feat[!is.na(get(paste0("promoter_beta_", g))) & is.finite(get(g)),
  .(target = g, x = get(paste0("promoter_beta_", g)), y = get(g))]))
meth_long[, target := factor(target, levels = targets)]
ann_meth <- meth[, .(target = factor(gene, levels = targets),
  lab = sprintf("rho = %.2f\nP = %s", promoter_beta_rho, fmt_p(promoter_beta_p)))]
pB <- ggplot(meth_long, aes(x, y, colour = target)) +
  geom_point(size = 0.45, alpha = 0.42, stroke = 0) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.42, linetype = "solid") +
  geom_text(data = ann_meth, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = -0.08, vjust = 1.25, size = 2.35, lineheight = 0.92, colour = "grey10") +
  facet_wrap(~target, scales = "free", nrow = 1) +
  scale_colour_manual(values = pal, guide = "none") +
  labs(x = "Promoter mean beta (450K)", y = expression(log[2]~"expression"), title = "Promoter methylation") +
  theme_pub(base_size = 8) +
  theme(panel.spacing.x = unit(5, "pt"), strip.text = element_text(face = "bold", hjust = 0))

# ---- C: TME association heatmap (rho with FDR stars) ----
tme[, score_clean := sub("^TME_", "", score)]
score_levels <- c("Macrophage", "CAF", "Endothelial", "Tcell", "Cytotoxic")
tme[, target := factor(target, levels = rev(targets))]
tme[, score_clean := factor(score_clean, levels = score_levels)]
tme[, star := ifelse(fdr < 0.05, ifelse(fdr < 0.001, "***", ifelse(fdr < 0.01, "**", "*")), "")]
pC <- ggplot(tme, aes(score_clean, target)) +
  geom_tile(aes(fill = rho), colour = "white", linewidth = 0.55) +
  geom_text(aes(label = sprintf("%.2f%s", rho, star)), size = 2.25, colour = "grey10") +
  scale_fill_gradient2(low = div_low, mid = div_mid, high = div_high, midpoint = 0,
                       limits = c(-0.4, 0.4), name = "Spearman rho") +
  labs(x = NULL, y = NULL, title = "TME association",
       subtitle = "* FDR<0.05  ** <0.01  *** <0.001") +
  theme_pub(base_size = 8, legend_position = "right") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), plot.subtitle = element_text(size = 6.4)) +
  guides(fill = guide_colourbar(barheight = unit(1.15, "cm"), barwidth = unit(0.22, "cm"),
                                title.vjust = 0.8))

# ---- D: conditional partial R2 by block (lollipop, facet by target) ----
vd[, block_lab := c(cnv_cont = "CNV", promoter_beta = "Promoter methylation",
                    TME_Macrophage = "Macrophage score", TME_CAF = "CAF score")[block]]
vd[, block_lab := factor(block_lab, levels = rev(c("CNV", "Promoter methylation", "Macrophage score", "CAF score")))]
vd[, target := factor(target, levels = targets)]
pD <- ggplot(vd, aes(x = partial_R2, y = block_lab, colour = block_lab)) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.25) +
  geom_segment(aes(x = 0, xend = partial_R2, y = block_lab, yend = block_lab),
               colour = "grey55", linewidth = 0.35, show.legend = FALSE) +
  geom_point(size = 1.7, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f%%", 100 * partial_R2)), hjust = -0.18,
            size = 2.2, colour = "grey10") +
  facet_grid(. ~ target, scales = "free_x") +
  scale_colour_manual(values = pal_blocks, guide = "none") +
  scale_x_continuous(labels = function(x) paste0(round(100 * x), "%"),
                     expand = expansion(mult = c(0.03, 0.50)), breaks = c(0, 0.05, 0.10)) +
  labs(x = "Partial R2 (conditional, not additive)", y = NULL,
       title = "Conditional partial R2 by block") +
  theme_pub(base_size = 8) +
  theme(panel.spacing.x = unit(14, "pt"), axis.text.y = element_text(size = 6.8),
        axis.text.x = element_text(size = 6.8),
        strip.text = element_text(face = "bold", hjust = 0))

bottom <- (pC | pD) + plot_layout(widths = c(0.82, 1.38))
fig <- (pA / pB / bottom) +
  plot_layout(heights = c(1, 1, 1.15)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 10))
base <- file.path(figdir, "FigV4_1_TCGA_multiomics_attribution")
save_fig(fig, base, width = 8.5, height = 8.8, dpi = 300)
cat("saved:", base, "\n")