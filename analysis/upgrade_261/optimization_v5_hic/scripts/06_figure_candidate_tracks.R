# 06_figure_candidate_tracks.R
# Figure V5-2: 100 kb compartment (PC1) tracks around ITGB1, ARPC1B and ACTR2,
# plus TSS-bin PC1 comparison across libraries; also saves local O/E correlation table.

setwd("E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v5_hic")
source("scripts/00_plot_style.R")
source("scripts/01_hic_common.R")
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

dir.create("06_integration/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("06_integration/tables", showWarnings = FALSE, recursive = TRUE)

pal_lib <- c(Ncepi = "#0072B2", Carcinoma_1 = "#D55E00", Carcinoma_2 = "#009E73")
lt_lib <- c(Ncepi = "solid", Carcinoma_1 = "longdash", Carcinoma_2 = "dotted")
sh_lib <- c(Ncepi = 16, Carcinoma_1 = 17, Carcinoma_2 = 15)
lib_lab <- c(Ncepi = "Ncepi", Carcinoma_1 = "Carcinoma*-1", Carcinoma_2 = "Carcinoma*-2")

comp <- fread("03_candidate_loci/candidate_chroms_compartment_100kb.csv")
cand <- fread("03_candidate_loci/candidate_genes_compartment_100kb.csv")
comp[, library := factor(library, levels = names(pal_lib))]
cand[, library := factor(library, levels = names(pal_lib))]

# Smooth PC1 for display (500 kb centred rolling mean), keep NA for uncovered bins
setorder(comp, library, chrom, bin)
comp[, pc1_smooth := frollmean(pc1, n = 5, align = "center", na.rm = TRUE),
     by = .(library, chrom)]

track_list <- list()
for (g in c("ITGB1", "ARPC1B", "ACTR2")) {
  cg <- cand[gene == g]
  ch <- cg$chrom[1]
  cb <- cg$center_bin[1]
  strand <- ifelse(g == "ITGB1", "\u2212", "+")
  d <- comp[chrom == ch & abs(bin - cb) <= 100]
  d[, `:=`(rel_Mb = (bin - cb) * 0.1,
           is_tss = bin == cb,
           locus = sprintf("%s (%s, %s strand)", g, ch, strand))]
  track_list[[g]] <- d
}
track_dt <- rbindlist(track_list)
track_dt[, locus := factor(locus, levels = unique(track_dt$locus)[match(
  c("ITGB1", "ARPC1B", "ACTR2"),
  sub(" .*", "", unique(track_dt$locus)))])]
# robust explicit order
track_dt[, locus := factor(locus, levels = c(
  "ITGB1 (chr10, \u2212 strand)",
  "ARPC1B (chr7, + strand)",
  "ACTR2 (chr2, + strand)"))]

p_track <- ggplot(track_dt, aes(x = rel_Mb, y = pc1_smooth, colour = library, linetype = library)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = Inf,
           fill = "#FDE8E0", alpha = 0.55) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0,
           fill = "#E3EEF7", alpha = 0.55) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.35, linetype = "dashed") +
  geom_line(linewidth = 0.62, na.rm = TRUE) +
  geom_point(data = track_dt[is_tss == TRUE],
             aes(x = 0, y = pc1, colour = library, shape = library),
             size = 2.0, stroke = 0.4) +
  facet_wrap(~ locus, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = pal_lib, labels = lib_lab, name = "Library") +
  scale_linetype_manual(values = lt_lib, labels = lib_lab, name = "Library") +
  scale_shape_manual(values = sh_lib, labels = lib_lab, name = "Library") +
  scale_x_continuous(breaks = seq(-10, 10, 2),
                     limits = c(-10.1, 10.1), expand = expansion(mult = c(0.01, 0.01))) +
  labs(x = "Relative position to TSS (Mb)",
       y = "Compartment PC1 (100 kb, smoothed)") +
  theme_pub(base_size = 7.5) +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 7.5, hjust = 0),
        panel.spacing.y = unit(4, "pt"))

cand[, gene := factor(gene, levels = c("ITGB1", "ARPC1B", "ACTR2"))]
p_dot <- ggplot(cand, aes(x = pc1_100kb, y = gene, colour = library, shape = library)) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3) +
  geom_point(position = position_dodge(width = 0.65), size = 2.2) +
  scale_colour_manual(values = pal_lib, labels = lib_lab, name = "Library") +
  scale_shape_manual(values = sh_lib, labels = lib_lab, name = "Library") +
  labs(x = "PC1 at TSS bin (100 kb)", y = NULL) +
  theme_pub(base_size = 7.5) +
  theme(legend.position = "none")

fig2 <- (p_track / p_dot) +
  plot_layout(heights = c(4, 1.15)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 9))

save_plot_bundle(fig2, "06_integration/figures/FigV5_2_candidate_compartment_tracks_100kb",
                 width = 7.0, height = 7.4)
cat("FigV5_2 saved.\n")

# Local O/E correlation between libraries for each candidate locus
heat <- fread("03_candidate_loci/candidate_loci_heatmap_100kb_long.csv")
heat[, pair_id := paste0(x_bin, "_", y_bin)]
heat <- heat[x_bin != y_bin & is.finite(oe) & oe > 0]
pair_cor <- rbindlist(lapply(c("ITGB1", "ARPC1B", "ACTR2"), function(g) {
  d <- heat[gene == g]
  w <- dcast(d, pair_id ~ library, value.var = "log2oe")
  libs <- c("Ncepi", "Carcinoma_1", "Carcinoma_2")
  out <- list()
  for (i in 1:2) for (j in (i + 1):3) {
    x <- w[[libs[i]]]; y <- w[[libs[j]]]
    ok <- is.finite(x) & is.finite(y)
    out[[paste(libs[i], libs[j], sep = "_")]] <- data.table(
      gene = g, comparison = paste0(libs[i], "_vs_", libs[j]),
      n_pairs = sum(ok),
      pearson_r = cor(x[ok], y[ok], method = "pearson"),
      spearman_rho = cor(x[ok], y[ok], method = "spearman")
    )
  }
  rbindlist(out)
}))
fwrite(pair_cor, "06_integration/tables/candidate_locus_oe_correlation.csv")
print(pair_cor)