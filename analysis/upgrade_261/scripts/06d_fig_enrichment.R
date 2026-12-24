# 06d_fig_enrichment.R
suppressPackageStartupMessages({library(ggplot2); library(data.table); library(patchwork)})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
edir <- file.path(root, "02_virtual_perturbation/tables/enrichment")
outdir <- file.path(root, "06_integration/figures"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

clean <- function(x) {
  x <- sub("^HALLMARK_", "", x); x <- sub("^REACTOME_", "", x); x <- sub("^GOBP_", "", x); x <- sub("^KEGG_", "", x)
  gsub("_", " ", tolower(x))
}
fg_panel <- function(ds, tg, title) {
  f <- file.path(edir, sprintf("summary_%s_%s_main5000.csv", ds, tg))
  d <- fread(f)
  x <- d[type == "fgsea" & collection %in% c("Hallmark", "KEGG")]
  x <- x[, head(.SD[order(padj)], 8), by = collection]
  x[, term := factor(clean(term), levels = rev(unique(clean(term[order(padj)]))))]
  x[, neglog := -log10(padj)]
  ggplot(x, aes(neglog, term, size = abs(stat), color = stat)) +
    geom_point() +
    scale_color_gradient2(low = "#2166AC", mid = "grey85", high = "#B2182B", midpoint = 0, name = "NES") +
    scale_size_continuous(range = c(2.5, 6.5), name = "|NES|") +
    facet_grid(collection ~ ., scales = "free_y", space = "free_y") +
    labs(x = expression("-log"[10]*"(FDR)"), y = NULL, title = paste0(title, " — FGSEA")) +
    theme_bw(base_size = 9) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_line(color = "grey92", linewidth = 0.25),
          strip.text.y = element_text(angle = 0, face = "bold", size = 8.5),
          plot.title = element_text(face = "bold", size = 10),
          axis.text.y = element_text(size = 8.2, color = "black"), axis.text.x = element_text(size = 8))
}
ora_panel <- function(ds, tg, title) {
  d <- fread(file.path(edir, sprintf("summary_%s_%s_main5000.csv", ds, tg)))
  x <- d[type == "ORA"]
  x <- x[, head(.SD[order(padj)], 4), by = collection]
  x <- head(x[order(padj)], 14)
  x[, term := factor(clean(term), levels = rev(unique(clean(term[order(padj)]))))]
  x[, neglog := -log10(padj)]
  ggplot(x, aes(neglog, term, size = stat, color = collection)) +
    geom_point(alpha = 0.9) +
    scale_color_manual(values = c(Hallmark = "#E08214", KEGG = "#5E3C99", GO_BP = "#1B7837"), name = "Library") +
    scale_size_continuous(range = c(3, 6), name = "Gene count") +
    labs(x = expression("-log"[10]*"(adjusted P)"), y = NULL, title = paste0(title, " — ORA of shared genes")) +
    theme_bw(base_size = 9) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_line(color = "grey92", linewidth = 0.25),
          plot.title = element_text(face = "bold", size = 10),
          axis.text.y = element_text(size = 8.2, color = "black"), axis.text.x = element_text(size = 8),
          legend.position = "right", legend.text = element_text(size = 7.5), legend.title = element_text(size = 8))
}
f1 <- fg_panel("SCC", "ITGB1", "CSCC · ITGB1"); o1 <- ora_panel("SCC", "ITGB1", "CSCC · ITGB1")
f2 <- fg_panel("ADC", "ARPC1B", "ADC · ARPC1B"); o2 <- ora_panel("ADC", "ARPC1B", "ADC · ARPC1B")
top <- f1 + o1 + plot_layout(widths = c(1.45, 1))
bot <- f2 + o2 + plot_layout(widths = c(1.45, 1))
p <- (top / bot) + plot_annotation(tag_levels = "A")
ggsave(file.path(outdir, "Fig4_pathway_enrichment.pdf"), p, width = 14.5, height = 12.6, device = cairo_pdf)
ggsave(file.path(outdir, "Fig4_pathway_enrichment.png"), p, width = 14.5, height = 12.6, dpi = 300)
cat("saved Fig4\n")