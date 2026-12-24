# 03_plot_v7.R
# v7 orthogonal validation figures: HPA IHC/IF, ProteinTalks proteome, GSE208654 spatial maps & co-localization
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(tidyr); library(scales)
  library(cowplot); library(png); library(grid)
})
ROOT <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v7_orthogonal"
FIG <- file.path(ROOT, "06_integration", "figures")
TAB <- file.path(ROOT, "06_integration", "tables")
RES <- file.path(ROOT, "results")
HPA <- file.path(ROOT, "data", "hpa")
source("E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v5_hic/scripts/00_plot_style.R")
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

# ---------- Figure 1: HPA IHC / IF + patient-level IHC distribution ----------
img_panel <- function(path, title, subtitle = NULL) {
  img <- if (grepl("\\.jpe?g$", path, ignore.case = TRUE)) jpeg::readJPEG(path) else png::readPNG(path)
  p <- ggdraw() +
    draw_image(img, x = 0.02, y = 0.14, width = 0.96, height = 0.80) +
    draw_label(title, x = 0.02, y = 0.99, hjust = 0, vjust = 1, size = 6.7, fontface = "bold") +
    theme_void()
  if (!is.null(subtitle)) p <- p + draw_label(subtitle, x = 0.02, y = 0.075, hjust = 0, vjust = 1, size = 5.9, colour = "grey25")
  p + theme(plot.margin = margin(1.5, 2, 1.5, 2))
}
p_itgb1_ihc <- img_panel(file.path(HPA, "images", "HPA_ITGB1_cervical_cancer_IHC_CAB003434_High.jpg"),
                         "ITGB1 · cervical cancer IHC", "High staining (CAB003434; HPA)")
p_itgb1_nrm <- img_panel(file.path(HPA, "images", "HPA_ITGB1_normal_cervix_IHC_9047_B_7_3_medium.jpg"),
                         "ITGB1 · normal cervix IHC", "Squamous epithelium: medium (tissue table)")
p_itgb1_if  <- img_panel(file.path(HPA, "images", "HPA_ITGB1_IF_selected_large.jpg"),
                         "ITGB1 · ICC-IF", "Plasma membrane; focal adhesion sites")
p_arpc_ihc <- img_panel(file.path(HPA, "images", "HPA_ARPC1B_cervical_cancer_IHC_HPA004832_Low.jpg"),
                         "ARPC1B · cervical cancer IHC", "Low staining (HPA004832; HPA)")
p_arpc_nrm <- img_panel(file.path(HPA, "images", "HPA_ARPC1B_normal_cervix_IHC_14054_B_7_3_medium.jpg"),
                         "ARPC1B · normal cervix IHC", "Glandular / squamous: not detected")
p_arpc_if  <- img_panel(file.path(HPA, "images", "HPA_ARPC1B_IF_selected_large.jpg"),
                         "ARPC1B · ICC-IF", "Vesicles; cytosol")
p_actr_ihc <- img_panel(file.path(HPA, "images", "HPA_ACTR2_cervical_cancer_IHC_CAB005083_Medium.jpg"),
                         "ACTR2 · cervical cancer IHC", "Medium staining (CAB005083; HPA)")
p_actr_nrm <- img_panel(file.path(HPA, "images", "HPA_ACTR2_normal_cervix_IHC_13217_B_7_3_medium.jpg"),
                         "ACTR2 · normal cervix IHC", "Squamous: low; glandular: medium")
p_actr_if  <- img_panel(file.path(HPA, "images", "HPA_ACTR2_IF_selected_large.jpg"),
                         "ACTR2 · ICC-IF", "Cytosol; nucleoli")

img_grid <- plot_grid(p_itgb1_ihc, p_itgb1_nrm, p_itgb1_if,
                      p_arpc_ihc, p_arpc_nrm, p_arpc_if,
                      p_actr_ihc, p_actr_nrm, p_actr_if,
                      ncol = 3, align = "hv", axis = "tblr")
# IHC distribution
ann <- read.csv(file.path(TAB, "HPA_IHC_patient_annotations.csv"), stringsAsFactors = FALSE, check.names = FALSE)
ihc <- ann %>% filter(!is.na(antibody), antibody != "") %>%
  count(gene, antibody, staining) %>%
  group_by(gene, antibody) %>% mutate(n_total = sum(n), pct = 100 * n / n_total) %>% ungroup()
ihc$staining <- factor(ihc$staining, levels = c("High", "Medium", "Low", "Not detected"))
ihc$label <- paste0(ihc$gene, "\n", ihc$antibody, " (n=", ihc$n_total, ")")
# order: ITGB1 antibodies, ARPC1B, ACTR2
ihc$label <- factor(ihc$label, levels = rev(c(
  "ITGB1\nCAB003434 (n=11)", "ITGB1\nHPA069003 (n=12)", "ITGB1\nHPA059297 (n=10)",
  "ARPC1B\nHPA004832 (n=12)", "ACTR2\nCAB005083 (n=12)")))
pal_ihc <- c(High = "#B2182B", Medium = "#E69F00", Low = "#56B4E9", `Not detected` = "#D9D9D9")
p_ihc <- ggplot(ihc, aes(x = pct, y = label, fill = staining)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.25) +
  geom_text(aes(label = ifelse(n > 0, n, "")), position = position_stack(vjust = 0.5),
            size = 2.15, colour = "grey10") +
  scale_fill_manual(values = pal_ihc, breaks = c("High","Medium","Low","Not detected"), name = NULL) +
  scale_x_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Patients (% of antibody-evaluable cervical cancers)", y = NULL,
       title = "HPA cervical cancer IHC: patient-level staining distribution") +
  theme_pub(base_size = 7.5) +
  theme(legend.position = "right", axis.text.y = element_text(size = 6.2, lineheight = 0.9),
        panel.grid = element_blank())
fig1 <- ggdraw() +
  draw_plot(img_grid, x = 0, y = 0.26, width = 1, height = 0.74) +
  draw_plot(p_ihc, x = 0.03, y = 0.015, width = 0.94, height = 0.245) +
  draw_label("Human Protein Atlas (HPA) protein evidence: IHC in cervical cancer and normal cervix, ICC-IF subcellular localization, and patient-level IHC categories.\nImages are representative HPA examples (proteinatlas.org; accessed 2026-12-24).",
             x = 0.02, y = 0.005, hjust = 0, vjust = 0, size = 5.4, colour = "grey35")
save_fig(fig1, file.path(FIG, "FigV7_1_HPA_IHC_IF"), width = 7.2, height = 8.75)
cat("saved FigV7_1\n")

# ---------- Figure 2: ProteinTalks CESC paired proteome ----------
pp <- read.csv(file.path(TAB, "HPA_ProteinTalks_pairs.csv"), stringsAsFactors = FALSE)
pp_long <- pp %>% pivot_longer(cols = c("nontumor_log2", "tumor_log2"), names_to = "group", values_to = "log2") %>%
  mutate(group = factor(group, levels = c("nontumor_log2", "tumor_log2"), labels = c("Non-tumor", "Tumor")))
paired_panel <- function(gene, subtitle) {
  d <- pp_long %>% filter(gene == !!gene)
  stats <- d %>% group_by(patient_id) %>% summarise(diff = log2[group == "Tumor"] - log2[group == "Non-tumor"], .groups = "drop")
  up <- sum(stats$diff > 0); dn <- sum(stats$diff < 0)
  d <- d %>% left_join(stats %>% select(patient_id, diff), by = "patient_id") %>% mutate(dir = ifelse(diff > 0, "Higher in tumor", ifelse(diff < 0, "Lower in tumor", "Unchanged")))
  ggplot(d, aes(x = group, y = log2)) +
    geom_line(aes(group = patient_id), colour = "grey78", linewidth = 0.25) +
    geom_point(aes(fill = dir), shape = 21, size = 1.15, stroke = 0.15, colour = "grey15") +
    scale_fill_manual(values = c("Higher in tumor" = "#B2182B", "Lower in tumor" = "#2166AC", "Unchanged" = "grey60"), name = NULL) +
    labs(x = NULL, y = expression(Protein~abundance~(log[2]~intensity)), title = gene,
         subtitle = paste0(subtitle, "\n", up, "/", nrow(stats), " pairs higher in tumor")) +
    theme_pub(base_size = 7.8) +
    theme(legend.position = "bottom", legend.direction = "horizontal")
}
p_arpc <- paired_panel("ARPC1B", "HPA ProteinTalks CESC: 51 paired tumors\nlog2FC = 0.56, adj. P = 9.47e-8\npaired Wilcoxon P = 3.91e-7")
p_actr <- paired_panel("ACTR2", "HPA ProteinTalks CESC: 51 paired tumors\nlog2FC = -0.04, adj. P = 0.565\npaired Wilcoxon P = 0.599")
fig2 <- plot_grid(p_arpc, p_actr, ncol = 2, align = "hv", axis = "tblr")
fig2 <- ggdraw() +
  draw_plot(fig2, x = 0, y = 0.075, width = 1, height = 0.925) +
  draw_label("ITGB1: 0/51 tumors and 0/51 non-tumors detected in ProteinTalks CESC; paired proteome test not evaluable.",
             x = 0.015, y = 0.018, hjust = 0, vjust = 0, size = 5.8, colour = "grey35")
save_fig(fig2, file.path(FIG, "FigV7_2_ProteinTalks_paired_proteome"), width = 6.6, height = 3.65)
cat("saved FigV7_2\n")

# ---------- Figure 3: spatial maps of MPscore and candidate genes ----------
spots <- read.csv(gzfile(file.path(ROOT, "data", "spatial", "spatial_spots.csv.gz")), stringsAsFactors = FALSE, check.names = FALSE)
spots$stage <- factor(spots$stage, levels = c("Normal", "HSIL", "CSCC", "ADC"))
mor <- read.csv(file.path(RES, "spatial_morans_I.csv"), stringsAsFactors = FALSE)
map_features <- c(MPscore_z = "MPscore", ITGB1_z = "ITGB1", ARPC1B_z = "ARPC1B", ACTR2_z = "ACTR2")
long <- spots %>%
  select(stage, array_row, array_col, all_of(names(map_features))) %>%
  pivot_longer(cols = all_of(names(map_features)), names_to = "feature", values_to = "value") %>%
  filter(is.finite(value)) %>%
  group_by(stage, feature) %>% mutate(pct = percent_rank(value)) %>% ungroup() %>%
  mutate(feature_lab = factor(map_features[feature], levels = unname(map_features)))
mor_sub <- mor %>% filter(feature %in% names(map_features), stage %in% levels(spots$stage)) %>%
  mutate(feature_lab = factor(map_features[feature], levels = unname(map_features)),
         stage = factor(stage, levels = levels(spots$stage)),
         lab = sprintf("I = %.2f", moran_I))
fig3 <- ggplot(long, aes(x = array_col, y = -array_row, colour = pct)) +
  geom_point(size = 0.95, shape = 16, stroke = 0) +
  geom_text(data = mor_sub, aes(x = 3, y = -3, label = lab), inherit.aes = FALSE,
            hjust = 0, vjust = 1, size = 2.2, colour = "grey15") +
  scale_colour_gradientn(colours = c("#F7FBFF", "#DEEBF7", "#9ECAE1", "#4292C6", "#08519C", "#08306B"),
                         limits = c(0, 1), labels = label_percent(accuracy = 1), name = "Within-section\npercentile") +
  facet_grid(feature_lab ~ stage) +
  coord_fixed(ratio = 1.0, expand = FALSE) +
  scale_x_continuous(limits = c(0, 128), breaks = NULL) +
  scale_y_continuous(limits = c(-78, 0), breaks = NULL) +
  labs(x = "Array column", y = "Array row",
       caption = "Spot array coordinates (Visium v1 orange-crate grid); colour = within-section percentile rank of spot score (0-100%).\nEach panel is one tissue section; I = Moran's I (6-nearest-neighbour weights, 499 permutations). H&E overlay not shown.") +
  theme_pub(base_size = 7.2) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
        panel.border = element_rect(colour = "grey85", fill = NA, linewidth = 0.25),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 7.0),
        strip.text.y = element_text(angle = 0, hjust = 0),
        panel.spacing = unit(2.2, "pt"), legend.position = "right",
        legend.title = element_text(size = 6.0), legend.text = element_text(size = 5.8),
        legend.key.width = unit(0.3, "cm"), legend.key.height = unit(0.75, "cm"),
        axis.title = element_text(size = 6.5),
        plot.caption = element_text(size = 5.5, colour = "grey35", hjust = 0))
save_fig(fig3, file.path(FIG, "FigV7_3_spatial_candidate_maps"), width = 7.4, height = 4.75)
cat("saved FigV7_3\n")

# ---------- Figure 4: spatial co-localization heatmap + Moran's I summary ----------
corr <- read.csv(file.path(RES, "spatial_correlations.csv"), stringsAsFactors = FALSE)
corr$stage <- factor(corr$stage, levels = c("Normal", "HSIL", "CSCC", "ADC"))
corr$feature_lab <- recode(corr$feature, ITGB1 = "ITGB1", ARPC1B = "ARPC1B", ACTR2 = "ACTR2", MPscore_z = "MPscore")
corr$feature_lab <- factor(corr$feature_lab, levels = c("MPscore", "ITGB1", "ARPC1B", "ACTR2"))
sig_order <- c("Lysosome", "Glycolysis", "Macrophage", "CAF", "T_cell", "Epithelial", "Proliferation")
corr$signature <- factor(corr$signature, levels = rev(sig_order))
p_heat <- ggplot(corr, aes(x = signature, y = feature_lab, fill = spearman_rho)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-0.25, 0.82),
                       breaks = c(-0.2, 0, 0.4, 0.8), name = "Spearman rho") +
  facet_wrap(~stage, nrow = 1) +
  labs(x = NULL, y = NULL, title = "Spatial spot-level co-localization") +
  theme_pub(base_size = 7.2) +
  theme(axis.text.x = element_text(angle = 42, hjust = 1, vjust = 1, size = 6.1),
        axis.text.y = element_text(size = 6.5), strip.text = element_text(size = 7.1),
        legend.position = "bottom", legend.key.width = unit(0.5, "cm"),
        panel.grid = element_blank(), plot.title = element_text(size = 7.6))
mor2 <- mor %>% filter(stage %in% levels(spots$stage)) %>%
  filter(feature %in% c("MPscore_z","ITGB1","ARPC1B","ACTR2","Lysosome","Glycolysis","Macrophage","CAF","Epithelial","T_cell","Proliferation")) %>%
  mutate(feature_lab = recode(feature, MPscore_z = "MPscore"),
         feature_lab = factor(feature_lab, levels = rev(c("MPscore","Lysosome","Glycolysis","Macrophage","CAF","Epithelial","T_cell","Proliferation","ITGB1","ARPC1B","ACTR2"))),
         stage = factor(stage, levels = c("Normal","HSIL","CSCC","ADC")))
pal_stage <- c(Normal = "#4D4D4D", HSIL = "#0072B2", CSCC = "#D55E00", ADC = "#009E73")
sh_stage <- c(Normal = 16, HSIL = 17, CSCC = 15, ADC = 18)
p_mor <- ggplot(mor2, aes(x = moran_I, y = feature_lab, colour = stage, shape = stage)) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_point(size = 1.2, alpha = 0.9) +
  scale_colour_manual(values = pal_stage, name = NULL) +
  scale_shape_manual(values = sh_stage, name = NULL) +
  scale_x_continuous(limits = c(-0.05, 0.9), breaks = c(0, 0.25, 0.5, 0.75)) +
  labs(x = "Moran's I", y = NULL, title = "Spatial autocorrelation") +
  theme_pub(base_size = 7.0) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "pt"),
        legend.key.height = unit(0.25, "cm"), panel.grid = element_blank(),
        axis.text.y = element_text(size = 5.9), plot.title = element_text(size = 7.6))
fig4 <- p_heat + p_mor + plot_layout(widths = c(2.45, 1.0), guides = "collect") &
  theme(legend.position = "bottom")
fig4 <- fig4 + plot_annotation(caption = "Spearman correlations are descriptive: spots are spatially autocorrelated and one section per stage was analysed; no cross-stage inferential test is implied.\nMoran's I uses 6-nearest-neighbour spatial weights (499 permutations); values near 0 indicate no spatial structure.",
                                theme = theme(plot.caption = element_text(size = 5.6, colour = "grey35", hjust = 0)))
save_fig(fig4, file.path(FIG, "FigV7_4_spatial_colocalization_Moran"), width = 7.4, height = 4.65)
cat("saved FigV7_4\n")

# ---------- Figure 5: stage summary (descriptive; depth-matched sensitivity) ----------
dm <- read.csv(file.path(RES, "spatial_depth_matched_sensitivity.csv"), stringsAsFactors = FALSE)
dm$stage <- factor(dm$stage, levels = c("Normal","HSIL","CSCC","ADC"))
# long genes
dl <- dm %>% select(stage, ends_with("_mean_logexpr_dm")) %>% pivot_longer(-stage) %>% mutate(gene = sub("_mean_logexpr_dm","",name))
dl$gene <- factor(dl$gene, levels = c("ITGB1","ARPC1B","ACTR2"))
pA <- ggplot(dl, aes(stage, value, colour = gene, group = gene)) +
  geom_line(linewidth = 0.35, alpha = 0.9) + geom_point(size = 1.5) +
  scale_colour_manual(values = c(ITGB1 = "#0072B2", ARPC1B = "#D55E00", ACTR2 = "#009E73"), name = NULL) +
  labs(x = NULL, y = "Mean log1p(CP10K), 800-UMI downsampled", title = "Depth-matched expression") +
  theme_pub(base_size = 7.2) + theme(legend.position = "bottom")
pB <- ggplot(dm, aes(stage, MPscore_mean_raw_dm, group = 1)) +
  geom_line(colour = "#7F0000", linewidth = 0.4) + geom_point(colour = "#7F0000", size = 1.6, shape = 16) +
  labs(x = NULL, y = "Mean raw MPscore, 800-UMI downsampled", title = "MP programme") +
  theme_pub(base_size = 7.2)
fig5 <- pA + pB + plot_layout(widths = c(1.35, 1)) +
  plot_annotation(caption = "Descriptive only: one tissue section per stage; spots with >=800 UMI were downsampled to 800 UMI\n(Normal 100%, HSIL 81.3%, CSCC 99.8%, ADC 67.7% spots retained). No biological-replicate inference is possible.",
                  theme = theme(plot.caption = element_text(size = 5.6, colour = "grey35", hjust = 0)))
save_fig(fig5, file.path(FIG, "FigV7_5_spatial_stage_depth_matched"), width = 6.8, height = 3.0)
cat("saved FigV7_5\n")