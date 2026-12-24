# 07_plot_tad.R
# v6 TAD figures: FigV6_1 candidate-locus insulation tracks; FigV6_2 boundary conservation.
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})
base_dir <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v6_tad_loop"
source("E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v5_hic/scripts/00_plot_style.R")
plot_dir <- file.path(base_dir, "results", "plot_data")
tad_dir <- file.path(base_dir, "results", "tad")
fig_dir <- file.path(base_dir, "06_integration", "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

pal_lib <- c(Ncepi = "#0072B2", Carcinoma_1 = "#D55E00", Carcinoma_2 = "#009E73")
lt_lib <- c(Ncepi = "solid", Carcinoma_1 = "dashed", Carcinoma_2 = "dotted")
lab_lib <- c(Ncepi = "Ncepi", Carcinoma_1 = "Carcinoma*-1", Carcinoma_2 = "Carcinoma*-2")

# ---------------- FigV6_1 ----------------
tr <- read.csv(file.path(plot_dir, "plot_TAD_tracks_40kb.csv"), stringsAsFactors = FALSE)
bd <- read.csv(file.path(plot_dir, "plot_TAD_boundaries_candidate.csv"), stringsAsFactors = FALSE)
locus_levels <- c("ITGB1 (chr10)", "ARPC1B (chr7)", "ACTR2 (chr2)")
tr$locus <- factor(paste0(tr$gene, " (", tr$chrom, ")"), levels = locus_levels)
bd$locus <- factor(paste0(bd$gene, " (", bd$chrom, ")"), levels = locus_levels)
tr$library <- factor(tr$library, levels = names(pal_lib))
bd$library <- factor(bd$library, levels = names(pal_lib))

p1 <- ggplot(tr, aes(x = rel_kb, y = score, colour = library, linetype = library, group = library)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.25) +
  geom_vline(xintercept = 0, colour = "grey45", linetype = "dashed", linewidth = 0.28) +
  geom_line(linewidth = 0.42) +
  geom_point(data = bd, aes(x = rel_kb, y = score, colour = library), inherit.aes = FALSE,
             shape = 16, size = 1.05) +
  scale_colour_manual(values = pal_lib, labels = lab_lib) +
  scale_linetype_manual(values = lt_lib, labels = lab_lib) +
  facet_wrap(~ locus, nrow = 1) +
  labs(x = "Distance to TSS (kb)", y = "Insulation score (log2 vs chromosome median)",
       colour = "Sample", linetype = "Sample",
       caption = "40 kb bins, 400 kb insulating window. Dashed line, TSS; points, called TAD boundaries; scores < -3 (coverage gaps) omitted.") +
  theme_pub(base_size = 8, legend_position = "bottom") +
  theme(panel.spacing = unit(0.32, "cm"),
        strip.text = element_text(face = "bold", size = 8),
        legend.key.width = unit(0.52, "cm"),
        plot.caption = element_text(size = 6.3))

save_fig(p1, file.path(fig_dir, "FigV6_1_TAD_insulation_candidate_loci"),
         width = 7.2, height = 2.85, dpi = 300)

# ---------------- FigV6_2 ----------------
corr <- read.csv(file.path(tad_dir, "tad_insulation_correlation.csv"), stringsAsFactors = FALSE)
corr <- corr[is.na(corr$region) | corr$region == "", ]
ov <- read.csv(file.path(tad_dir, "tad_boundary_overlap.csv"), stringsAsFactors = FALSE)
ov <- ov[ov$tol_kb == 40, ]
mk_comp <- function(a, b) {
  ifelse(a == "Ncepi" & b == "Carcinoma_1", "Ncepi vs Carc*-1",
  ifelse(a == "Ncepi" & b == "Carcinoma_2", "Ncepi vs Carc*-2", "Carc*-1 vs Carc*-2"))
}
corr$comparison <- mk_comp(corr$lib_a, corr$lib_b)
ov$comparison <- mk_comp(ov$lib_a, ov$lib_b)
comp_levels <- c("Ncepi vs Carc*-1", "Ncepi vs Carc*-2", "Carc*-1 vs Carc*-2")
corr$comparison <- factor(corr$comparison, levels = comp_levels)
ov$comparison <- factor(ov$comparison, levels = comp_levels)
corr$chrom <- factor(corr$chrom, levels = c("chr2", "chr7", "chr10"))
ov$chrom <- factor(ov$chrom, levels = c("chr2", "chr7", "chr10"))

pA <- ggplot(corr, aes(x = comparison, y = chrom, fill = pearson_r)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", pearson_r)), size = 2.4, colour = "black") +
  scale_fill_gradientn(colours = c("#F7FBFF", "#9ECAE1", "#2171B5", "#08306B"),
                       limits = c(0.60, 1.00), oob = squish, name = "Pearson r") +
  labs(title = "A  Insulation profile correlation", x = NULL, y = NULL) +
  theme_pub(base_size = 7.4, legend_position = "bottom") +
  theme(axis.text.x = element_text(angle = 18, hjust = 1, size = 6.3),
        legend.key.width = unit(0.35, "cm"), legend.key.height = unit(0.22, "cm"))

pB <- ggplot(ov, aes(x = comparison, y = chrom, fill = jaccard)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", jaccard)), size = 2.4, colour = "black") +
  scale_fill_gradientn(colours = c("#FFF5EB", "#FDBE85", "#E6550D", "#A63603"),
                       limits = c(0.30, 0.75), oob = squish, name = "Jaccard") +
  labs(title = "B  TAD boundary overlap (±40 kb)", x = NULL, y = NULL) +
  theme_pub(base_size = 7.4, legend_position = "bottom") +
  theme(axis.text.x = element_text(angle = 18, hjust = 1, size = 6.3),
        legend.key.width = unit(0.35, "cm"), legend.key.height = unit(0.22, "cm"))

str <- read.csv(file.path(tad_dir, "tad_boundary_strength_changes.csv"), stringsAsFactors = FALSE)
str <- str[tolower(as.character(str$shared_all3)) == "true", ]
long <- rbind(
  data.frame(diff = "Carc*-1 - Ncepi", delta = str$delta_C1_minus_Ncepi),
  data.frame(diff = "Carc*-2 - Ncepi", delta = str$delta_C2_minus_Ncepi)
)
long$diff <- factor(long$diff, levels = c("Carc*-1 - Ncepi", "Carc*-2 - Ncepi"))
med_lab <- aggregate(delta ~ diff, long, median)
pC <- ggplot(long, aes(x = diff, y = delta, fill = diff)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.28) +
  geom_boxplot(width = 0.42, outlier.shape = NA, alpha = 0.55, linewidth = 0.32, colour = "grey20") +
  geom_jitter(width = 0.07, size = 0.38, alpha = 0.35, colour = "grey15") +
  geom_text(data = med_lab, aes(x = diff, y = 1.25, label = sprintf("median %.2f", delta)),
            inherit.aes = FALSE, size = 2.3) +
  scale_fill_manual(values = c("Carc*-1 - Ncepi" = "#D55E00", "Carc*-2 - Ncepi" = "#009E73")) +
  labs(title = "C  Shared TAD boundary strength", x = NULL,
       y = "Boundary strength difference (log2)") +
  ylim(-1.4, 1.4) +
  theme_pub(base_size = 7.4, legend_position = "none")

z <- read.csv(file.path(plot_dir, "plot_ARPC1B_boundary_zoom.csv"), stringsAsFactors = FALSE)
z$library <- factor(z$library, levels = names(pal_lib))
pD <- ggplot(z, aes(x = pos_mb, y = log2_insulation, colour = library, linetype = library, group = library)) +
  geom_vline(xintercept = 100.04, colour = "grey55", linetype = "dashed", linewidth = 0.28) +
  geom_line(linewidth = 0.5) +
  annotate("text", x = 100.09, y = -1.18, label = "candidate boundary\n(+1.03-1.07 Mb of TSS)",
           hjust = 0, size = 2.2, colour = "grey20", lineheight = 0.95) +
  scale_colour_manual(values = pal_lib, labels = lab_lib) +
  scale_linetype_manual(values = lt_lib, labels = lab_lib) +
  labs(title = "D  ARPC1B downstream boundary zoom", x = "chr7 position (Mb)",
       y = "Insulation score (log2)", colour = "Sample", linetype = "Sample") +
  theme_pub(base_size = 7.4, legend_position = "bottom") +
  theme(legend.key.width = unit(0.45, "cm"))

p2 <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1, 1)) +
  plot_annotation(caption = "TAD analysis on chr2, chr7 and chr10 (40 kb bins; 400 kb insulating window; boundary: local minimum, log2 score < -0.3, prominence >= 0.2).\nPanel D dashed line, chr7:100.04 Mb; Carcinoma*-2 boundary at chr7:100.00 Mb.",
                  theme = theme(plot.caption = element_text(size = 6.2, colour = "grey35", hjust = 0, lineheight = 1.05))) &
  theme(plot.margin = margin(4, 6, 3, 3))

save_fig(p2, file.path(fig_dir, "FigV6_2_TAD_boundary_conservation"),
         width = 7.2, height = 5.9, dpi = 300)
cat("TAD figures saved\n")