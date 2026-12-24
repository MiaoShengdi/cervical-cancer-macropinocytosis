# 06f_fig_drug.R DrugReflector top candidates across disease-direction signatures
suppressPackageStartupMessages({library(ggplot2); library(data.table)})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
tdir <- file.path(root, "05_drugreflector/tables")
outdir <- file.path(root, "06_integration/figures"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
sigs <- c(CSCC_meta_Tumor_vs_Normal = "CSCC meta\n(Tumor vs Normal)",
          ADC_meta_Tumor_vs_Normal = "ADC meta\n(Tumor vs Normal)",
          ADC_GSE145372_Tumor_vs_Normal = "ADC GSE145372\n(Tumor vs Normal)")
dts <- rbindlist(lapply(names(sigs), function(s) {
  d <- fread(file.path(tdir, paste0(s, "_top30.csv"))); d[, sig := sigs[[s]]]; d
}))
top <- dts[rank <= 9, unique(compound)]
x <- dts[compound %in% top]
x[, sig := factor(sig, levels = unname(sigs))]
x[, compound := factor(compound, levels = rev(unique(x[order(rank), compound])))]
x[, rank_lab := as.character(rank + 1)]
p <- ggplot(x, aes(sig, compound, fill = rank + 1)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = rank_lab), size = 2.7) +
  scale_fill_gradientn(colors = c("#08306B", "#2171B5", "#6BAED6", "#DEEBF7"), limits = c(1, 30), name = "Rank") +
  labs(x = NULL, y = NULL, title = "DrugReflector priority compounds across disease-direction signatures",
       subtitle = "Top-30 ranked compounds per signature; only compounds ranking in the top 10 of any signature are shown") +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(size = 8.5, face = "bold", color = "black"),
        axis.text.y = element_text(size = 8.5, color = "black"), plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 8.5, color = "grey30"), legend.position = "right")
ggsave(file.path(outdir, "Fig6_drugreflector_top_compounds.pdf"), p, width = 7.8, height = 8.8, device = cairo_pdf)
ggsave(file.path(outdir, "Fig6_drugreflector_top_compounds.png"), p, width = 7.8, height = 8.8, dpi = 300)
cat("saved Fig6\n")