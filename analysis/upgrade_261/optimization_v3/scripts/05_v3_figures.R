# 05_v3_figures.R
# v3 supplementary optimization figures (Nature-style, colorblind-friendly, 300 dpi TIF)
suppressPackageStartupMessages({
  library(ggplot2)
  library(data.table)
  library(patchwork)
  library(scales)
})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
v3 <- file.path(up, "optimization_v3")
out_dir <- file.path(v3, "06_integration_v3", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
pal <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")
theme_set(theme_classic(base_size = 9, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 10),
    plot.subtitle = element_text(size = 8, colour = "grey30"),
    axis.title = element_text(size = 9),
    axis.text = element_text(size = 8, colour = "black"),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9),
    legend.position = "bottom",
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 8),
    plot.margin = margin(6, 8, 4, 4)
  ))
save_fig <- function(p, name, w = 8, h = 5) {
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(out_dir, paste0(name, ".tif")), p, width = w, height = h, dpi = 300, compression = "lzw")
  cat("Saved", name, "\n")
}

# ============ FigV3_1 Firth vs ordinary Cox (OS) ============
fr <- fread(file.path(v3, "01_firth_cox", "tables", "tcga_firth_cox_summary.csv"))
fr <- fr[endpoint == "OS"]
sel <- list(
  c("SCC", "ITGB1", "target_expr"), c("SCC", "ITGB1", "module_pos"), c("SCC", "ITGB1", "MP_Score"),
  c("ADC", "ARPC1B", "target_expr"), c("ADC", "ARPC1B", "module_pos"), c("ADC", "ARPC1B", "MP_Score"),
  c("ADC", "ACTR2", "target_expr"), c("ADC", "ITGB1", "target_expr")
)
keep <- rbindlist(lapply(sel, function(x) fr[subtype == x[1] & target == x[2] & score == x[3]]))
keep[, score_lab := factor(score, levels = c("target_expr", "module_pos", "MP_Score"),
                           labels = c("Target expression", "module_pos", "MP score"))]
keep[, row_lab := paste(subtype, target, score_lab, sep = " · ")]
keep[, row_lab := factor(row_lab, levels = rev(row_lab))]
long <- rbindlist(list(
  keep[, .(row_lab, subtype, method = "Ordinary Cox (v2)", HR = HR_adj_v2,
           low = CI_low_adj_v2, high = CI_high_adj_v2, P = P_adj_v2)],
  keep[, .(row_lab, subtype, method = "Firth Cox (v3)", HR = HR_firth,
           low = CI_low_firth, high = CI_high_firth, P = P_firth)]
))
long[, p_lab := ifelse(is.na(P), "P=NA", paste0("P=", formatC(P, format = "g", digits = 2)))]
pA <- ggplot(long, aes(x = HR, y = row_lab, colour = method, shape = method)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey55", linewidth = 0.35) +
  geom_errorbarh(aes(xmin = low, xmax = high), height = 0.18, linewidth = 0.55,
                 position = position_dodge(width = 0.45)) +
  geom_point(size = 2.0, position = position_dodge(width = 0.45)) +
  geom_text(aes(x = high, label = p_lab), hjust = -0.08, size = 2.25, colour = "grey20",
            position = position_dodge(width = 0.45), show.legend = FALSE) +
  facet_grid(subtype ~ ., scales = "free_y", space = "free_y") +
  scale_x_log10(limits = c(0.45, 16), breaks = c(0.5, 1, 2, 4, 8, 16)) +
  scale_colour_manual(values = c(pal[1], pal[2])) +
  scale_shape_manual(values = c(16, 17)) +
  labs(x = "OS adjusted HR per SD (95% CI, log scale)", y = NULL,
       colour = NULL, shape = NULL,
       title = "Firth-penalized Cox complements ordinary multivariable Cox",
       subtitle = "TCGA-CESC OS; adjusted for age + stage (I-II vs III-IV) + grade (G1-2 vs G3-4)") +
  coord_cartesian(clip = "off") +
  theme(legend.box = "horizontal", strip.text.y = element_text(angle = 0, hjust = 0, face = "bold"),
        panel.spacing.y = unit(0.45, "lines"))
save_fig(pA, "FigV3_1_Firth_Cox_OS", w = 8.6, h = 5.4)

# ============ FigV3_2 Module random gene-set calibration ============
sc <- fread(file.path(v3, "03_module_calibration", "tables", "scTAM_random_set_calibration.csv"))
sc[, label := paste0(dataset_target, "\n", module)]
sc[, label := factor(label, levels = rev(unique(label)))]
sc[, sig := ifelse(empirical_P_abs < 0.05, "Empirical P < 0.05", "Empirical P >= 0.05")]
pB1 <- ggplot(sc, aes(y = label)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey55", linewidth = 0.35) +
  geom_errorbarh(aes(xmin = null_q025, xmax = null_q975), height = 0.22, colour = "grey55", linewidth = 0.6) +
  geom_point(aes(x = null_mean_diff), shape = 4, size = 1.8, colour = "grey45") +
  geom_point(aes(x = observed_donor_diff, colour = sig), size = 2.6) +
  geom_text(aes(x = observed_donor_diff,
                label = paste0("P=", formatC(empirical_P_abs, format = "g", digits = 2))),
            vjust = -0.9, size = 2.3, colour = "grey15") +
  scale_colour_manual(values = c("Empirical P < 0.05" = pal[2], "Empirical P >= 0.05" = "grey55")) +
  labs(x = "Donor-level Treat - Control module score difference", y = NULL, colour = NULL,
       title = "scTAM module calibration (500 expression-matched random sets)",
       subtitle = "Point = observed; grey bar = 95% null interval; x = null mean") +
  theme(legend.position = "bottom")
tc <- fread(file.path(v3, "03_module_calibration", "tables", "tcga_module_random_calibration.csv"))
tc[, label := paste0(subtype, "_", target, "\n", module)]
tc[, label := factor(label, levels = rev(unique(label)))]
tc[, sig := ifelse(empirical_P_abs < 0.05, "Empirical P < 0.05", "Empirical P >= 0.05")]
pB2 <- ggplot(tc, aes(y = label)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey55", linewidth = 0.35) +
  geom_errorbarh(aes(xmin = null_HR_q025, xmax = null_HR_q975), height = 0.22, colour = "grey55", linewidth = 0.6) +
  geom_point(aes(x = null_median_HR), shape = 4, size = 1.8, colour = "grey45") +
  geom_point(aes(x = observed_HR_meanZ, colour = sig), size = 2.6) +
  geom_text(aes(x = observed_HR_meanZ,
                label = paste0("P=", formatC(empirical_P_abs, format = "g", digits = 2))),
            vjust = -0.9, size = 2.3, colour = "grey15") +
  scale_x_log10() +
  scale_colour_manual(values = c("Empirical P < 0.05" = pal[2], "Empirical P >= 0.05" = "grey55")) +
  labs(x = "TCGA OS adjusted HR per SD (mean-z module, log scale)", y = NULL, colour = NULL,
       title = "TCGA module calibration (200 expression-matched random sets)",
       subtitle = "Point = observed; grey bar = 95% null interval; x = null median") +
  theme(legend.position = "bottom")
pB <- (pB1 / pB2) + plot_layout(heights = c(1, 1)) + plot_annotation(tag_levels = "A")
save_fig(pB, "FigV3_2_module_random_calibration", w = 8.8, h = 6.4)

# ============ FigV3_3 BRD mapping ============
map_dir <- file.path(v3, "02_brd_mapping", "tables")
read_map <- function(f) {
  d <- fread(file.path(map_dir, f))
  d <- d[order(rank)]
  d[, mapped := as.logical(mapped)]
  d
}
mk_top <- function(d, title, n = 12) {
  dd <- d[mapped == TRUE][order(rank)][1:min(n, sum(d$mapped))]
  dd[, label := compound_name]
  dd[, label := factor(label, levels = rev(label))]
  dd[, jak := grepl("JAK", moa, ignore.case = TRUE)]
  dd
}
a <- mk_top(read_map("clean_drug_top500_CSCC_meta_Tumor_vs_Normal_mapped.csv"), "CSCC meta Tumor vs Normal")
b <- mk_top(read_map("clean_drug_top500_ADC_meta_v2_clean_Tumor_vs_Normal_mapped.csv"), "clean ADC meta Tumor vs Normal")
pC1 <- ggplot(a, aes(x = logit, y = label, fill = jak)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = paste0("rank ", rank + 1)), hjust = -0.08, size = 2.2, colour = "grey25") +
  scale_fill_manual(values = c("FALSE" = pal[1], "TRUE" = pal[2])) +
  coord_cartesian(clip = "off") +
  labs(x = "DrugReflector logit", y = NULL, fill = "JAK inhibitor",
       title = "CSCC meta · top mapped hits",
       subtitle = "Orange = JAK inhibitor") +
  theme(legend.position = "none")
pC2 <- ggplot(b, aes(x = logit, y = label, fill = jak)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = paste0("rank ", rank + 1)), hjust = -0.08, size = 2.2, colour = "grey25") +
  scale_fill_manual(values = c("FALSE" = pal[1], "TRUE" = pal[2])) +
  coord_cartesian(clip = "off") +
  labs(x = "DrugReflector logit", y = NULL, fill = "JAK inhibitor",
       title = "clean ADC meta · top mapped hits",
       subtitle = "Orange = JAK inhibitor") +
  theme(legend.position = "none")
cov <- fread(file.path(map_dir, "clean_drug_mapping_coverage.csv"))
cov[, short := sub("^clean_drug_top500_", "", file)]
cov[, short := sub("_mapped\\.csv$", "", short)]
cov <- cov[grepl("top500", file)]
cov[, short := gsub("\\.csv$", "", short)]
cov[, short := gsub("_", " ", short)]
cov[, short := factor(short, levels = rev(short))]
pC3 <- ggplot(cov, aes(x = mapped_pct, y = short)) +
  geom_col(fill = pal[3], width = 0.65) +
  geom_text(aes(label = paste0(n_mapped, "/", n_total)), hjust = -0.1, size = 2.3) +
  xlim(0, 75) +
  labs(x = "Mapped to Broad Repurposing Hub (%)", y = NULL,
       title = "Mapping coverage (top 500 lists)") +
  theme(axis.text.y = element_text(size = 7))
pC <- (pC1 | pC2) / pC3 + plot_layout(heights = c(1.6, 1)) + plot_annotation(tag_levels = "A")
save_fig(pC, "FigV3_3_BRD_compound_mapping", w = 9.2, h = 7.4)

# ============ FigV3_4 CellChat permutation + network stability ============
lr <- fread(file.path(v3, "04_cellchat_perm_network", "tables", "cellchat_donor_permutation_LR.csv"))
lr_plot <- lr[pair_id != "TOTAL_top_LR" & (exact_perm_P <= 0.10 | manual_key == TRUE)]
lr_plot[, neglogp := -log10(exact_perm_P)]
lr_plot[, pair_lab := paste0(subtype, " · ", pair_id)]
lr_plot[, pair_lab := factor(pair_lab, levels = rev(pair_lab[order(exact_perm_P)]))]
pD1 <- ggplot(lr_plot, aes(x = neglogp, y = pair_lab, colour = subtype, shape = manual_key)) +
  geom_vline(xintercept = -log10(0.05), linetype = 2, colour = "grey55", linewidth = 0.35) +
  geom_point(size = 2.3) +
  scale_colour_manual(values = c(SCC = pal[1], ADC = pal[2])) +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17), labels = c("CellChat top", "NicheNet key")) +
  labs(x = "-log10(donor-label exact permutation P)", y = NULL, colour = "Subtype", shape = NULL,
       title = "Donor-label permutation of LR communication scores",
       subtitle = "All cells; sender-to-macrophage pseudobulk LR score; exact permutation over donors") +
  theme(legend.box = "vertical")
pw <- fread(file.path(v3, "04_cellchat_perm_network", "tables", "network_subnetwork_pairwise_stability.csv"))
pw[, subtype := factor(subtype, levels = c("SCC", "ADC"))]
pD2 <- ggplot(pw, aes(x = subtype, y = jaccard_top50k, fill = subtype)) +
  geom_violin(alpha = 0.25, colour = "grey35", linewidth = 0.35, width = 0.7) +
  geom_boxplot(width = 0.22, outlier.shape = NA, colour = "grey25", linewidth = 0.35) +
  geom_jitter(width = 0.08, size = 1.0, alpha = 0.7) +
  scale_fill_manual(values = c(SCC = pal[1], ADC = pal[2])) +
  labs(x = NULL, y = "Pairwise Jaccard (top 50k edges)", fill = NULL,
       title = "10 PCNet subnetworks consensus stability",
       subtitle = "Pairwise overlap of top 50k edges (45 pairs)") +
  theme(legend.position = "none")
pD3 <- ggplot(pw, aes(x = subtype, y = spearman_common_top50k, fill = subtype)) +
  geom_violin(alpha = 0.25, colour = "grey35", linewidth = 0.35, width = 0.7) +
  geom_boxplot(width = 0.22, outlier.shape = NA, colour = "grey25", linewidth = 0.35) +
  geom_jitter(width = 0.08, size = 1.0, alpha = 0.7) +
  scale_fill_manual(values = c(SCC = pal[1], ADC = pal[2])) +
  labs(x = NULL, y = "Pairwise Spearman rho (common edges)", fill = NULL,
       title = "Edge-weight concordance across subnetworks",
       subtitle = "Pairwise Spearman on common top-50k edges") +
  theme(legend.position = "none")
pD <- pD1 / (pD2 | pD3) + plot_layout(heights = c(1.35, 1)) + plot_annotation(tag_levels = "A")
save_fig(pD, "FigV3_4_CellChat_permutation_network_stability", w = 9.2, h = 8.0)
cat("All v3 figures saved.\n")