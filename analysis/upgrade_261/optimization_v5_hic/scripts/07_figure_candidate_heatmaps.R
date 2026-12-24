# 07_figure_candidate_heatmaps.R
# Figure V5-3: 100 kb observed/expected contact maps around ITGB1, ARPC1B, ACTR2
# in Ncepi, Carcinoma*-1 and Carcinoma*-2 (hg19; +/- 2 Mb around TSS).

setwd("E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v5_hic")
source("scripts/00_plot_style.R")
source("scripts/01_hic_common.R")
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

dir.create("06_integration/figures", showWarnings = FALSE, recursive = TRUE)
heat <- fread("03_candidate_loci/candidate_loci_heatmap_100kb_long.csv")
lib_lab <- c(Ncepi = "Ncepi", Carcinoma_1 = "Carcinoma*-1", Carcinoma_2 = "Carcinoma*-2")
heat[, `:=`(
  gene = factor(gene, levels = c("ITGB1", "ARPC1B", "ACTR2")),
  library = factor(library, levels = names(lib_lab), labels = lib_lab)
)]

p <- ggplot(heat, aes(x = x_rel_Mb, y = y_rel_Mb, fill = log2oe_capped)) +
  geom_tile() +
  geom_vline(xintercept = 0, colour = "grey25", linewidth = 0.3, linetype = "dashed") +
  geom_hline(yintercept = 0, colour = "grey25", linewidth = 0.3, linetype = "dashed") +
  facet_grid(gene ~ library) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-1.5, 1.5),
                       breaks = c(-1.5, -0.75, 0, 0.75, 1.5),
                       labels = c("\u2264-1.5", "-0.75", "0", "0.75", "\u22651.5"),
                       name = expression(log[2](O/E)), na.value = "grey96") +
  scale_x_continuous(breaks = seq(-2, 2, 1), limits = c(-2.05, 2.05),
                     expand = expansion(mult = c(0.005, 0.005))) +
  scale_y_continuous(breaks = seq(-2, 2, 1), limits = c(-2.05, 2.05),
                     expand = expansion(mult = c(0.005, 0.005))) +
  coord_fixed() +
  labs(x = "Relative position to TSS (Mb)",
       y = "Relative position to TSS (Mb)") +
  theme_pub(base_size = 7.5, legend_position = "right") +
  theme(strip.text.x = element_text(size = 7.2, hjust = 0.5),
        strip.text.y = element_text(size = 7.2, angle = 270, hjust = 0),
        panel.spacing = unit(3, "pt"),
        legend.title = element_text(size = 6.6),
        legend.key.height = unit(0.5, "cm"))

save_plot_bundle(p, "06_integration/figures/FigV5_3_candidate_contact_maps_100kb",
                 width = 7.3, height = 6.9)
cat("FigV5_3 saved.\n")