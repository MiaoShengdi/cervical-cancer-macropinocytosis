# 05_figure_qc_compartment.R
# Figure V5-1: DLO Hi-C QC, reproducibility and 1 Mb A/B compartment landscape.

setwd("E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v5_hic")
source("scripts/00_plot_style.R")
source("scripts/01_hic_common.R")
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

dir.create("06_integration/figures", showWarnings = FALSE, recursive = TRUE)

pal_lib <- c(Ncepi = "#0072B2", Carcinoma_1 = "#D55E00", Carcinoma_2 = "#009E73")
lt_lib <- c(Ncepi = "solid", Carcinoma_1 = "longdash", Carcinoma_2 = "dotted")
sh_lib <- c(Ncepi = 16, Carcinoma_1 = 17, Carcinoma_2 = 15)
lib_lab <- c(Ncepi = "Ncepi", Carcinoma_1 = "Carcinoma*-1", Carcinoma_2 = "Carcinoma*-2")
run_lab <- c(
  CRR045288 = "CRR045288\n(Carcinoma*-1)",
  CRR045289 = "CRR045289\n(Carcinoma*-2 r1)",
  CRR045290 = "CRR045290\n(Carcinoma*-2 r2)",
  CRR045291 = "CRR045291\n(Carcinoma*-2 r3)",
  CRR045292 = "CRR045292\n(Ncepi)"
)
run_order <- c("CRR045288", "CRR045289", "CRR045290", "CRR045291", "CRR045292")
qc <- fread("01_qc/run_qc_summary.csv")
qc[, lib_group := factor(fcase(run == "CRR045292", "Ncepi",
                               run == "CRR045288", "Carcinoma_1",
                               default = "Carcinoma_2"),
                          levels = names(pal_lib))]
qc[, run_f := factor(run, levels = run_order)]
qc[, pct_cis := cis_fraction * 100]

# (a) pairwise correlation heatmap
cw <- fread("01_qc/pairwise_run_correlation_1Mb_wide.csv")
cor_long <- melt(cw, id.vars = "run", variable.name = "run2", value.name = "r")
cor_long[, `:=`(run_f = factor(run, levels = rev(run_order)),
                run2_f = factor(run2, levels = run_order))]
p_a <- ggplot(cor_long, aes(x = run2_f, y = run_f, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.3f", r)), size = 2.15, colour = "grey10") +
  scale_fill_gradientn(colours = c("#F7FBFF", "#DEEBF7", "#9ECAE1", "#4292C6", "#08519C"),
                       limits = c(0.93, 1), name = "Pearson r") +
  scale_x_discrete(labels = run_lab[run_order]) +
  scale_y_discrete(labels = run_lab[run_order]) +
  labs(x = NULL, y = NULL) +
  coord_fixed() +
  theme_pub(base_size = 7.5, legend_position = "right") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1, size = 6.1),
        axis.text.y = element_text(size = 6.1),
        axis.line = element_blank(), axis.ticks = element_blank(),
        panel.grid = element_blank())

# (b) cis fraction lollipop
p_b <- ggplot(qc, aes(x = pct_cis, y = run_f, colour = lib_group)) +
  geom_segment(aes(x = 50, xend = pct_cis, y = run_f, yend = run_f),
               colour = "grey82", linewidth = 0.45) +
  geom_point(size = 2.4, shape = 16) +
  geom_text(aes(label = sprintf("%.1f%%", pct_cis)), hjust = -0.35,
            size = 2.25, colour = "grey20") +
  scale_colour_manual(values = pal_lib, labels = lib_lab) +
  scale_x_continuous(limits = c(50, 80), breaks = seq(50, 80, 10),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_y_discrete(labels = run_lab) +
  labs(x = "Cis contacts (% of 1 Mb matrix)", y = NULL, colour = "Library") +
  theme_pub(base_size = 7.5) +
  theme(legend.position = "bottom", panel.grid.major.y = element_blank())

# (c) distance-decay curves
decay <- fread("01_qc/distance_decay_1Mb_summary.csv")
decay[, library := factor(library, levels = names(pal_lib))]
decay_plot <- decay[distance_Mb >= 1 & distance_Mb <= 200]
p_c <- ggplot(decay_plot, aes(x = distance_Mb, y = mean_contact_norm,
                              colour = library, linetype = library)) +
  geom_line(linewidth = 0.65) +
  scale_x_log10(limits = c(1, 200), breaks = c(1, 2, 5, 10, 20, 50, 100, 200),
                labels = c("1", "2", "5", "10", "20", "50", "100", "200")) +
  scale_y_log10(breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10)) +
  scale_colour_manual(values = pal_lib, labels = lib_lab, name = "Library") +
  scale_linetype_manual(values = lt_lib, labels = lib_lab, name = "Library") +
  labs(x = "Genomic distance (Mb, log scale)",
       y = "Mean normalized cis contacts (a.u., log scale)") +
  theme_pub(base_size = 7.5) +
  theme(legend.position = "bottom")

# (d) genome-wide PC1 concordance
common <- fread("02_compartment/compartment_bins_1Mb_wide_common.csv")
mp <- fread("02_compartment/MP110_compartment_1Mb.csv")
cand_df <- mp[is_candidate == TRUE & !is.na(pc1_Ncepi)]
r_all <- cor(common$Ncepi, common$mean_carcinoma)
conc_pct <- 100 * mean(sign(common$Ncepi) == sign(common$mean_carcinoma))
p_d <- ggplot(common, aes(x = Ncepi, y = mean_carcinoma)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey65", linewidth = 0.35) +
  geom_point(size = 0.4, alpha = 0.45, colour = "#2166AC") +
  geom_point(data = cand_df, aes(x = pc1_Ncepi, y = mean_carcinoma_pc1),
             inherit.aes = FALSE, size = 2.6, shape = 18,
             colour = pal_target[cand_df$gene]) +
  geom_text_repel(data = cand_df,
                  aes(x = pc1_Ncepi, y = mean_carcinoma_pc1, label = gene),
                  inherit.aes = FALSE, size = 2.3, min.segment.length = 0,
                  box.padding = 0.25, point.padding = 0.15,
                  segment.colour = "grey55", segment.size = 0.25,
                  max.overlaps = Inf, seed = 1) +
  labs(x = "Ncepi PC1 (1 Mb)", y = "Mean carcinoma PC1 (1 Mb)",
       subtitle = sprintf("r = %.3f; concordant bins = %.1f%% (n = %s)",
                          r_all, conc_pct, format(nrow(common), big.mark = ","))) +
  coord_equal(xlim = range(c(common$Ncepi, common$mean_carcinoma)),
              ylim = range(c(common$Ncepi, common$mean_carcinoma))) +
  theme_pub(base_size = 7.5) +
  theme(plot.subtitle = element_text(size = 6.6, colour = "grey30"))

fig1 <- (p_a | p_b) / (p_c | p_d) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 9))

save_plot_bundle(fig1, "06_integration/figures/FigV5_1_HiC_QC_compartment",
                 width = 7.2, height = 6.3)
cat("FigV5_1 saved.\n")