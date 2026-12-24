# 06b_fig_upstream.R Upstream candidate evidence heatmap
suppressPackageStartupMessages({library(ggplot2); library(data.table); library(patchwork)})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
outdir <- file.path(root, "06_integration/figures"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
d <- fread(file.path(root, "03_upstream_regulation/tables/upstream_candidates.csv"))
d[, fdr_max := pmax(FDR_TCGA, FDR_scTAM)]
d[, score := n_support * 10 + (-log10(fdr_max + 1e-300)) * 0.01]
catmap <- c(TF_activity = "TF", TF = "TF", ECM_ligand = "ECM", integrin_partner = "Integrin",
            Arp23_complex = "Arp2/3", WAVE_regulator = "WAVE/reg")
sel <- rbindlist(lapply(c("ITGB1", "ARPC1B", "ACTR2"), function(tg) {
  x <- d[target == tg & consistent_sign == TRUE & n_support >= 2]
  x <- x[order(-n_support, category == "TF", -rho_TCGA)]
  x <- unique(x, by = "gene")
  x[order(-n_support, -rho_TCGA)][1:min(12, nrow(x))]
}))
sel[, cat_short := catmap[category]]
sel[, lab := paste0(gene, "  [", cat_short, "]")]
# keep ordering per target by rho_TCGA
sel[, lab := factor(lab, levels = unique(sel[order(target, rho_TCGA), lab]))]
sel[, target_lab := factor(target, levels = c("ITGB1", "ARPC1B", "ACTR2"),
                           labels = c("CSCC · ITGB1", "ADC · ARPC1B", "ADC · ACTR2"))]
l <- melt(sel, id.vars = c("target", "target_lab", "lab", "gene", "category", "cat_short", "FDR_TCGA", "FDR_scTAM"),
          measure.vars = c("rho_TCGA", "rho_scTAM"), variable.name = "evidence", value.name = "rho")
l[, fdr := ifelse(evidence == "rho_TCGA", FDR_TCGA, FDR_scTAM)]
l[, ev := factor(evidence, levels = c("rho_TCGA", "rho_scTAM"),
                 labels = c("TCGA-CESC bulk", "scTAM single-cell"))]
l[, stars := fifelse(fdr < 1e-4, "****", fifelse(fdr < 1e-3, "***", fifelse(fdr < 0.01, "**", fifelse(fdr < 0.05, "*", ""))))]
l[, txt := sprintf("%.2f%s", rho, stars)]
p <- ggplot(l, aes(ev, lab, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = txt), size = 2.6, color = "black") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-0.8, 0.8), breaks = c(-0.6, -0.3, 0, 0.3, 0.6), name = "Spearman rho") +
  facet_wrap(~ target_lab, ncol = 1, scales = "free_y") +
  labs(x = NULL, y = NULL, title = "Upstream candidate evidence for the perturbation targets",
       caption = "Tile: Spearman rho (target expression vs candidate). Stars: FDR *<0.05  **<0.01  ***<0.001  ****<0.0001.") +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(), strip.text = element_text(face = "bold", hjust = 0, size = 10.5),
        axis.text.x = element_text(size = 9, face = "bold", color = "black"),
        axis.text.y = element_text(size = 8.5, color = "black"),
        plot.title = element_text(face = "bold", size = 12),
        plot.caption = element_text(size = 8, color = "grey30", hjust = 0),
        legend.position = "right")
ggsave(file.path(outdir, "Fig2_upstream_regulation.pdf"), p, width = 8.2, height = 11.5, device = cairo_pdf)
ggsave(file.path(outdir, "Fig2_upstream_regulation.png"), p, width = 8.2, height = 11.5, dpi = 300)
cat("saved Fig2\n")