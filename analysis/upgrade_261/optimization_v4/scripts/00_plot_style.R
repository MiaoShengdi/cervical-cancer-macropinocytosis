# 00_plot_style.R
# Shared publication-style theme and palettes for v4 figures.
# Theme structure adapted from RCAC Bioinformatics, "Publication-Quality Plots for Genomics"
# (theme_publication: theme_minimal %+replace% clean axes/strip/title; here switched to theme_classic
# to remove major gridlines entirely and tuned for compact multi-panel journal figures).
# Colors: Okabe-Ito colorblind-safe palette for targets/complexes; NPG journal palette via ggsci
# for variance blocks; RdBu/Blues from ColorBrewer conventions for heatmaps.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})

theme_pub <- function(base_size = 8, legend_position = "bottom") {
  theme_classic(base_size = base_size, base_family = "sans") %+replace%
    theme(
      panel.grid = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(colour = "grey15", linewidth = 0.35),
      axis.ticks = element_line(colour = "grey15", linewidth = 0.3),
      axis.ticks.length = unit(2.2, "pt"),
      axis.text = element_text(colour = "black", size = base_size - 0.7),
      axis.title = element_text(colour = "black", size = base_size),
      plot.title = element_text(face = "bold", size = base_size + 0.7, hjust = 0,
                                lineheight = 1.0, margin = margin(b = 2)),
      plot.title.position = "plot",
      plot.subtitle = element_text(size = base_size - 0.8, colour = "grey35", hjust = 0,
                                   lineheight = 1.05, margin = margin(b = 3)),
      plot.caption = element_text(size = base_size - 1.2, colour = "grey35", hjust = 0,
                                  lineheight = 1.05),
      plot.caption.position = "plot",
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = base_size, hjust = 0,
                                margin = margin(b = 2)),
      legend.position = legend_position,
      legend.title = element_text(size = base_size - 0.6, face = "plain"),
      legend.text = element_text(size = base_size - 0.7),
      legend.key.size = unit(0.28, "cm"),
      legend.key.width = unit(0.36, "cm"),
      legend.box.spacing = unit(2, "pt"),
      legend.margin = margin(1, 1, 1, 1),
      legend.background = element_blank(),
      plot.margin = margin(4, 5, 3, 3),
      plot.tag = element_text(face = "bold", size = base_size + 2,
                              margin = margin(r = 3, b = 1))
    )
}

# Okabe-Ito target colors (colorblind-safe; black/white-print friendly via facets + labels)
pal_target <- c(ITGB1 = "#0072B2", ARPC1B = "#D55E00", ACTR2 = "#009E73")
pal_genes5 <- c(ITGB1 = "#0072B2", ARPC1B = "#D55E00", ACTR2 = "#009E73",
                JAK1 = "#CC79A7", JAK2 = "#E69F00")

# NPG block colors (ggsci::pal_npg("nrc") indices 4, 1, 3, 6; used with direct y labels)
pal_blocks <- c(CNV = "#3C5488", `Promoter methylation` = "#E64B35",
                `Macrophage score` = "#00A087", `CAF score` = "#8491B4")

# MD / docking complexes: color + line type + point shape for redundant encoding
pal_complex <- c(`JAK2–baricitinib` = "#0072B2", `JAK1–filgotinib` = "#D55E00",
                 `JAK2–filgotinib` = "#009E73", `JAK1–baricitinib` = "#CC79A7")
lt_complex <- c(`JAK2–baricitinib` = "solid", `JAK1–filgotinib` = "longdash",
                `JAK2–filgotinib` = "dotted", `JAK1–baricitinib` = "dotdash")
sh_complex <- c(`JAK2–baricitinib` = 16, `JAK1–filgotinib` = 17,
                `JAK2–filgotinib` = 15, `JAK1–baricitinib` = 18)

# Continuous scales (ColorBrewer-style diverging and sequential blues)
div_low <- "#2166AC"; div_mid <- "#F7F7F7"; div_high <- "#B2182B"
seq_blue <- c("#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1", "#6BAED6", "#2171B5", "#08306B")

fmt_p <- function(p) {
  ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))
}

save_fig <- function(plot, base, width, height, dpi = 300) {
  ggsave(paste0(base, ".pdf"), plot, width = width, height = height, device = cairo_pdf, bg = "white")
  ggsave(paste0(base, ".png"), plot, width = width, height = height, dpi = dpi, bg = "white")
  ggsave(paste0(base, ".tif"), plot, width = width, height = height, dpi = dpi,
         device = "tiff", compression = "lzw", bg = "white")
}