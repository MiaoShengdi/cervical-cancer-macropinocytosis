# 08_plot_loops.R
# v6 loop figures: FigV6_3 TSS-anchored profiles + robust contact clusters;
# FigV6_4 40 kb O/E contact maps at candidate loci.
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})
base_dir <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v6_tad_loop"
source("E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v5_hic/scripts/00_plot_style.R")
plot_dir <- file.path(base_dir, "results", "plot_data")
loop_dir <- file.path(base_dir, "results", "loops")
fig_dir <- file.path(base_dir, "06_integration", "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

pal_lib <- c(Ncepi = "#0072B2", Carcinoma_1 = "#D55E00", Carcinoma_2 = "#009E73")
lt_lib <- c(Ncepi = "solid", Carcinoma_1 = "dashed", Carcinoma_2 = "dotted")
lab_lib <- c(Ncepi = "Ncepi", Carcinoma_1 = "Carcinoma*-1", Carcinoma_2 = "Carcinoma*-2")
gene_levels <- c("ITGB1", "ARPC1B", "ACTR2")

# ---------------- FigV6_3 ----------------
sm <- read.csv(file.path(plot_dir, "plot_TSS_profiles_smoothed.csv"), stringsAsFactors = FALSE)
cl <- read.csv(file.path(loop_dir, "TSS_anchor_robust_clusters.csv"), stringsAsFactors = FALSE)
sm$gene <- factor(sm$gene, levels = gene_levels)
sm$library <- factor(sm$library, levels = names(pal_lib))
cl$gene <- factor(cl$gene, levels = gene_levels)
cl$label <- ifelse(cl$rel_kb_start == cl$rel_kb_end,
                   sprintf("%+d", cl$rel_kb_start),
                   sprintf("%+d to %+d", cl$rel_kb_start, cl$rel_kb_end))

p_top <- ggplot() +
  geom_rect(data = cl, aes(xmin = rel_kb_start, xmax = rel_kb_end, ymin = 0, ymax = Inf),
            inherit.aes = FALSE, fill = "grey90", alpha = 0.75) +
  geom_vline(xintercept = 0, colour = "grey45", linetype = "dashed", linewidth = 0.28) +
  geom_line(data = sm, aes(x = rel_kb, y = oe_smooth, colour = library, linetype = library, group = library),
            linewidth = 0.5) +
  geom_point(data = sm, aes(x = rel_kb, y = oe_smooth, colour = library),
             size = 0.45, alpha = 0.8) +
  scale_colour_manual(values = pal_lib, labels = lab_lib) +
  scale_linetype_manual(values = lt_lib, labels = lab_lib) +
  facet_wrap(~ gene, nrow = 1) +
  coord_cartesian(ylim = c(0, 5.2)) +
  labs(title = "A  TSS-anchored 40 kb O/E profiles (3-bin running mean)",
       x = "Distance to TSS (kb)", y = "TSS-anchored O/E",
       colour = "Sample", linetype = "Sample",
       caption = "Shaded regions: cross-library robust TSS contact clusters (obs >= 10 and O/E >= 2 in all three libraries; 80 kb-1 Mb; 40 kb bins).") +
  theme_pub(base_size = 7.8, legend_position = "bottom") +
  theme(panel.spacing = unit(0.28, "cm"),
        strip.text = element_text(face = "bold", size = 8),
        legend.key.width = unit(0.5, "cm"),
        plot.caption = element_text(size = 6.3))

cl_long <- rbind(
  data.frame(gene = cl$gene, cluster_id = cl$cluster_id, label = cl$label,
             library = "Ncepi", ppm = cl$Ncepi_contact_ppm),
  data.frame(gene = cl$gene, cluster_id = cl$cluster_id, label = cl$label,
             library = "Carcinoma_1", ppm = cl$Carcinoma_1_contact_ppm),
  data.frame(gene = cl$gene, cluster_id = cl$cluster_id, label = cl$label,
             library = "Carcinoma_2", ppm = cl$Carcinoma_2_contact_ppm)
)
cl_label_map <- unique(cl_long[, c("gene", "cluster_id", "label")])
cl_label_map <- cl_label_map[order(cl_label_map$gene, cl_label_map$cluster_id), ]
cl_long$cluster <- paste0(cl_label_map$label[match(paste(cl_long$gene, cl_long$cluster_id),
                                                    paste(cl_label_map$gene, cl_label_map$cluster_id))])
cl_long$cluster <- gsub(" to ", " to ", cl_long$cluster)
cl_levels <- unique(cl_long$cluster[order(cl_long$gene, cl_long$cluster_id,
                                           match(cl_long$library, names(pal_lib)))])
# preserve cluster order per gene
cl_long$cluster <- factor(cl_long$cluster, levels = unique(cl_long$cluster[order(match(cl_long$gene, gene_levels), cl_long$cluster_id)]))
cl_long$library <- factor(cl_long$library, levels = names(pal_lib))

p_bot <- ggplot(cl_long, aes(x = cluster, y = ppm, colour = library, shape = library)) +
  geom_point(position = position_dodge(width = 0.50), size = 2.2, stroke = 0) +
  scale_colour_manual(values = pal_lib, labels = lab_lib) +
  scale_shape_manual(values = c(Ncepi = 16, Carcinoma_1 = 17, Carcinoma_2 = 15), labels = lab_lib) +
  scale_y_log10(breaks = c(10000, 30000, 100000, 250000),
                labels = c("10k", "30k", "100k", "250k")) +
  facet_wrap(~ gene, nrow = 1, scales = "free_x") +
  labs(title = "B  Quantification of robust TSS contact clusters",
       x = "Cluster distance to TSS (kb)", y = "TSS-anchor contacts (ppm)",
       colour = "Sample", shape = "Sample",
       caption = "Panel B: log10 y axis; points are contact fraction per million TSS-anchor contacts (80 kb-2 Mb).") +
  theme_pub(base_size = 7.8, legend_position = "none") +
  theme(panel.spacing = unit(0.28, "cm"),
        strip.text = element_text(face = "bold", size = 8),
        axis.text.x = element_text(size = 5.7, angle = 22, hjust = 1),
        plot.caption = element_text(size = 6.3),
        plot.margin = margin(4, 5, 3, 3))

p3 <- p_top / p_bot + plot_layout(heights = c(1.15, 1))
save_fig(p3, file.path(fig_dir, "FigV6_3_TSS_anchored_loops"),
         width = 7.2, height = 5.8, dpi = 300)

# ---------------- FigV6_4 ----------------
cm <- read.csv(file.path(plot_dir, "plot_contact_maps_OE_40kb.csv"), stringsAsFactors = FALSE)
cm$gene <- factor(cm$gene, levels = gene_levels)
cm$library <- factor(cm$library, levels = names(pal_lib))
cm$x_mb <- cm$x_rel_kb / 1000
cm$y_mb <- cm$y_rel_kb / 1000
cm$oe_plot <- pmin(pmax(cm$oe, 0), 3)

ann <- read.csv(file.path(plot_dir, "plot_loop_annotations.csv"), stringsAsFactors = FALSE)
ann$gene <- factor(ann$gene, levels = gene_levels)
ann1 <- data.frame(ann, x = ann$peak_rel_kb / 1000, y = 0)
ann2 <- data.frame(ann, x = 0, y = ann$peak_rel_kb / 1000)
ann_pts <- rbind(ann1, ann2)
ann_pts <- merge(ann_pts, data.frame(library = names(pal_lib)), by = NULL)
ann_pts$library <- factor(ann_pts$library, levels = names(pal_lib))
ann_pts$gene <- factor(ann_pts$gene, levels = gene_levels)

p4 <- ggplot(cm, aes(x = x_mb, y = y_mb, fill = oe_plot)) +
  geom_raster() +
  geom_hline(yintercept = 0, colour = "grey15", linetype = "dashed", linewidth = 0.24) +
  geom_vline(xintercept = 0, colour = "grey15", linetype = "dashed", linewidth = 0.24) +
  geom_point(data = ann_pts, aes(x = x, y = y), inherit.aes = FALSE,
             shape = 21, fill = NA, colour = "black", size = 1.55, stroke = 0.45) +
  scale_fill_gradientn(colours = c("#2166AC", "#F7F7F7", "#B2182B"),
                       values = c(0, 1 / 3, 1), limits = c(0, 3), oob = squish,
                       name = "O/E") +
  facet_grid(gene ~ library,
             labeller = labeller(library = c(Ncepi = "Ncepi", Carcinoma_1 = "Carcinoma*-1", Carcinoma_2 = "Carcinoma*-2"))) +
  scale_x_continuous(breaks = c(-1, -0.5, 0, 0.5, 1), labels = c("-1.0", "-0.5", "0", "0.5", "1.0")) +
  scale_y_continuous(breaks = c(-1, -0.5, 0, 0.5, 1), labels = c("-1.0", "-0.5", "0", "0.5", "1.0")) +
  coord_fixed() +
  labs(x = "Distance to TSS (Mb)", y = "Distance to TSS (Mb)",
       caption = "40 kb bins; O/E from chromosome-wide distance-decay expectation; clipped at 3. Dashed lines, TSS; open circles, cross-library robust TSS contact peaks.") +
  theme_pub(base_size = 6.8, legend_position = "right") +
  theme(panel.spacing = unit(0.10, "cm"),
        strip.text = element_text(face = "bold", size = 6.8),
        strip.text.y = element_text(angle = 0, hjust = 0),
        axis.text = element_text(size = 5.4),
        axis.title = element_text(size = 6.5),
        plot.caption = element_text(size = 6.1),
        legend.key.height = unit(0.38, "cm"),
        legend.key.width = unit(0.28, "cm"),
        plot.margin = margin(3, 5, 3, 3))

save_fig(p4, file.path(fig_dir, "FigV6_4_contact_maps_40kb"),
         width = 6.6, height = 6.9, dpi = 300)
cat("Loop figures saved\n")