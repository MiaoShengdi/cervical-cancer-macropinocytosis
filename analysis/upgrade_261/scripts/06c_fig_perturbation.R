# 06c_fig_perturbation.R Top perturbed genes across targets (KO vs OE)
suppressPackageStartupMessages({library(ggplot2); library(data.table); library(patchwork)})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
rdir <- file.path(root, "02_virtual_perturbation/results")
outdir <- file.path(root, "06_integration/figures"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
jobs <- list(c("SCC", "ITGB1", "CSCC · ITGB1"), c("ADC", "ARPC1B", "ADC · ARPC1B"),
             c("ADC", "ACTR2", "ADC · ACTR2"), c("ADC", "ITGB1", "ADC · ITGB1 (bridge)"))
plots <- list()
for (i in seq_along(jobs)) {
  ds <- jobs[[i]][1]; tg <- jobs[[i]][2]; lab <- jobs[[i]][3]
  ko <- fread(file.path(rdir, sprintf("%s_main5000_%s_KO_full.csv", ds, tg)))
  oe <- fread(file.path(rdir, sprintf("%s_main5000_%s_OE_full.csv", ds, tg)))
  top <- ko[gene != tg][order(-Z)][1:15, gene]
  x <- rbind(ko[gene %in% top, .(gene, Z, mode = "Virtual KO")], oe[gene %in% top, .(gene, Z, mode = "Virtual OE")])
  x[, gene := factor(gene, levels = rev(top))]
  p <- ggplot(x, aes(Z, gene, color = mode, shape = mode)) +
    geom_line(aes(group = gene), color = "grey75", linewidth = 0.5, orientation = "y") +
    geom_point(size = 2.1) +
    scale_color_manual(values = c("Virtual KO" = "#1B7837", "Virtual OE" = "#762A83"), name = NULL) +
    scale_shape_manual(values = c("Virtual KO" = 16, "Virtual OE" = 17), name = NULL) +
    labs(x = "Standardised perturbation magnitude (Z)", y = NULL, title = lab) +
    theme_bw(base_size = 10) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = 11.5),
          axis.text.y = element_text(face = "italic", size = 9.5, color = "black"),
          legend.position = "bottom", legend.text = element_text(size = 8.5))
  plots[[i]] <- p
}
p <- wrap_plots(plots, ncol = 2) + plot_annotation(tag_levels = "A")
ggsave(file.path(outdir, "Fig3_virtual_perturbation_top_genes.pdf"), p, width = 12.5, height = 10.5, device = cairo_pdf)
ggsave(file.path(outdir, "Fig3_virtual_perturbation_top_genes.png"), p, width = 12.5, height = 10.5, dpi = 300)
cat("saved Fig3\n")