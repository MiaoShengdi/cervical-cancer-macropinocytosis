# 06a_fig_bulk.R  Combined reference-style bulk volcano figure
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ggrepel); library(data.table)})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
outdir <- file.path(root, "06_integration/figures"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
mp <- readLines("E:/宫颈癌巨胞饮(Macropinocytosis)探究/巨胞饮相关基因列表.txt")
mp <- trimws(mp[nzchar(trimws(mp))])

mk <- function(ds, title) {
  d <- fread(file.path(root, "01_bulk_reference/results", paste0(ds, "_limma_all.csv")))
  d[, sig := fifelse(adj.P.Val < 0.05 & logFC > 0.585, "Up", fifelse(adj.P.Val < 0.05 & logFC < -0.585, "Down", "NS"))]
  d[, MP := gene %in% mp]
  d[, target := gene %in% c("ARPC1B", "ITGB1", "ACTR2")]
  lab <- unique(rbind(
    d[sig != "NS"][order(adj.P.Val)][1:12],
    d[target == TRUE]
  ))
  lab[, label := fifelse(gene == "ARPC1B", "ARPC1B", gene)]
  cols <- c(Up = "#C0392B", Down = "#2874A6", NS = "#D5D8DC")
  p <- ggplot(d, aes(logFC, -log10(adj.P.Val))) +
    geom_point(aes(color = sig, size = MP), alpha = 0.75, stroke = 0) +
    scale_color_manual(values = cols, name = NULL) +
    scale_size_manual(values = c(`FALSE` = 0.8, `TRUE` = 1.6), guide = "none") +
    geom_vline(xintercept = c(-0.585, 0.585), linetype = 2, linewidth = 0.3, color = "grey35") +
    geom_hline(yintercept = -log10(0.05), linetype = 2, linewidth = 0.3, color = "grey35") +
    geom_point(data = d[target == TRUE & gene == "ARPC1B"], shape = 21, fill = "#F4D03F", color = "black", size = 3.2, stroke = 0.7) +
    geom_text_repel(data = lab[gene == "ARPC1B"], aes(label = label), size = 4.2, fontface = "bold", nudge_y = 2, min.segment.length = 0, seed = 3) +
    geom_text_repel(data = lab[gene != "ARPC1B"], aes(label = gene), size = 2.9, color = "grey15", max.overlaps = 30, seed = 3,
                    segment.size = 0.25, box.padding = 0.25) +
    labs(title = title, x = expression("limma log"[2]*" fold change (Tumor vs Normal)"), y = expression("-log"[10]*"(adjusted P)"),
         caption = "ITGB1 / ACTR2 were not covered by the merged 5,562-gene background (NA, not negative); yellow = ARPC1B.") +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 12),
          legend.position = "bottom", legend.text = element_text(size = 9),
          axis.text = element_text(color = "black"))
  p
}
p1 <- mk("CSCC", "CSCC (merged ComBat, 4 cohorts; 826 DEG)")
p2 <- mk("ADC", "ADC (merged ComBat, 2 cohorts; 839 DEG)")
p <- p1 + p2 + plot_layout(ncol = 1, guides = "collect") + plot_annotation(tag_levels = "A")
ggsave(file.path(outdir, "Fig1_bulk_merged_volcano.pdf"), p, width = 14, height = 8.2, device = cairo_pdf)
ggsave(file.path(outdir, "Fig1_bulk_merged_volcano.png"), p, width = 14, height = 8.2, dpi = 300, type = "cairo")
cat("saved\n")