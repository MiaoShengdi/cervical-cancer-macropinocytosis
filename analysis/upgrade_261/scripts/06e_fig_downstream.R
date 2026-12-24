# 06e_fig_downstream.R Downstream chain: scTAM module score, TCGA Cox, mediation, immune link
suppressPackageStartupMessages({library(ggplot2); library(data.table); library(patchwork)})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
rdir <- file.path(root, "04_downstream_chain/results")
outdir <- file.path(root, "06_integration/figures"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ---- A: scTAM module scores ----
mods <- list(
  list(f = "scTAM_SCC_ITGB1_module_scores_cells.csv.gz", col = "module_pos", lab = "CSCC · ITGB1\nmodule_pos (n=137)"),
  list(f = "scTAM_ADC_ARPC1B_module_scores_cells.csv.gz", col = "module_pos", lab = "ADC · ARPC1B\nmodule_pos (n=13)"),
  list(f = "scTAM_ADC_ACTR2_module_scores_cells.csv.gz", col = "module_pos", lab = "ADC · ACTR2\nmodule_pos (n=26)")
)
pd <- rbindlist(lapply(mods, function(z) {
  d <- fread(file.path(rdir, z$f)); d[, score := get(z$col)]; d[, panel := z$lab]; d[, .(Type, score, panel)]
}))
pd[, panel := factor(panel, levels = sapply(mods, `[[`, "lab"))]
pA <- ggplot(pd, aes(Type, score, fill = Type)) +
  geom_violin(trim = TRUE, scale = "width", linewidth = 0.25, alpha = 0.85) +
  geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white", linewidth = 0.3) +
  scale_fill_manual(values = c(Control = "#9ECAE1", Treat = "#EF6548"), name = NULL) +
  facet_wrap(~panel, nrow = 1, scales = "free_y") +
  labs(x = NULL, y = "Module score (scTAM)", title = "Macrophage-intrinsic module scores, Treat vs Control") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        plot.title = element_text(face = "bold", size = 11),
        strip.text = element_text(size = 8.5, face = "bold"),
        axis.text = element_text(color = "black", size = 8.5), legend.position = "bottom")
# annotate Wilcoxon P from summaries
ann <- rbindlist(lapply(mods, function(z) {
  s <- fread(file.path(rdir, sub("_scores_cells.csv.gz", "_summary.csv", z$f)))
  tp <- ifelse(startsWith(z$f, "scTAM_SCC"), "SCC", "ADC")
  tg <- ifelse(grepl("ITGB1", z$f), "ITGB1", ifelse(grepl("ARPC1B", z$f), "ARPC1B", "ACTR2"))
  s[subtype == tp & target == tg & module == z$col, .(panel = z$lab, wilcox_P)]
}))
# add p labels via geom_text on top of each facet using y = Inf
pd_max <- pd[, .(ymax = max(score) * 1.04), by = panel]
ann <- merge(ann, pd_max, by = "panel"); ann[, panel := factor(panel, levels = levels(pd$panel))]
fmtp <- function(p) ifelse(p < 1e-300, "P < 1e-300", ifelse(p < 1e-4, sprintf("P = %.1e", p), sprintf("P = %.3f", p)))
ann[, lab := fmtp(wilcox_P)]
pA <- pA + geom_text(data = ann, aes(x = 1.5, y = ymax, label = lab), inherit.aes = FALSE, size = 2.8)

# ---- B: Cox forest (OS) ----
cf <- rbindlist(lapply(list(c("SCC", "ITGB1"), c("ADC", "ARPC1B"), c("ADC", "ACTR2")), function(z) {
  fread(file.path(rdir, sprintf("TCGA_%s_%s_module_cox.csv", z[1], z[2])))
}))
cf <- cf[endpoint == "OS" & score %in% c("target_expr", "module_pos")]
cf[, label := fifelse(score == "target_expr", paste0(target, " expression"), paste0(target, " module"))]
cf[, subtype := factor(subtype, levels = c("SCC", "ADC"), labels = c("CSCC (n=217, 54 events)", "ADC (n=41, 10 events)"))]
cf[, score_lab := fifelse(score == "target_expr", "Target expression", "Downstream module")]
cf[, txt := sprintf("%.2f (%.2f-%.2f), P=%.3g", HR_per_SD, CI_low, CI_high, P)]
pB <- ggplot(cf, aes(HR_per_SD, label, color = score_lab)) +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, color = "grey40") +
  geom_pointrange(aes(xmin = CI_low, xmax = CI_high), size = 0.35, linewidth = 0.5) +
  scale_x_log10() +
  scale_color_manual(values = c("Target expression" = "#B2182B", "Downstream module" = "#2166AC"), name = NULL) +
  facet_wrap(~subtype, ncol = 1, scales = "free_y") +
  labs(x = "Hazard ratio per SD (95% CI, log scale)", y = NULL, title = "TCGA-CESC overall survival (univariate Cox)") +
  theme_bw(base_size = 9.5) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        plot.title = element_text(face = "bold", size = 10.5), text = element_text(color = "black"),
        strip.text = element_text(size = 8.5, face = "bold"), legend.position = "bottom",
        axis.text.y = element_text(size = 8.5, color = "black"))

# ---- C: mediation (SCC ITGB1) ----
med <- fread(file.path(rdir, "TCGA_SCC_ITGB1_mediation.csv"))
med[, endpoint := factor(endpoint, levels = c("OS", "PFS", "DSS"))]
pC <- ggplot(med, aes(endpoint, prop_mediated * 100, color = endpoint)) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3, color = "grey40") +
  geom_pointrange(aes(ymin = boot_CI_low * 100, ymax = boot_CI_high * 100), size = 0.5, linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%\nP=%.2f", prop_mediated * 100, boot_P)), vjust = -0.55, size = 2.8, show.legend = FALSE) +
  scale_color_manual(values = c(OS = "#7570B3", PFS = "#1B9E77", DSS = "#D95F02"), guide = "none") +
  scale_y_continuous(limits = c(-22, 8)) +
  labs(x = NULL, y = "Proportion mediated (%)", title = "Exploratory mediation: ITGB1 -> module -> survival (CSCC)") +
  theme_bw(base_size = 9.5) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10.5),
        axis.text = element_text(color = "black"))

# ---- D: SCC module immune correlation ----
im <- fread(file.path(rdir, "TCGA_SCC_ITGB1_module_immune_cor.csv"))[score == "module_pos"]
im <- im[order(-spearman_rho)][1:10]
im[, term := gsub("_", " ", sub("^HALLMARK_", "", immune_score))]
im[, term := factor(term, levels = rev(unique(term[order(spearman_rho)])))]
im[, stars := fifelse(FDR < 1e-4, "****", fifelse(FDR < 1e-3, "***", fifelse(FDR < 0.01, "**", fifelse(FDR < 0.05, "*", ""))))]
im[, txt := sprintf("%.2f%s", spearman_rho, stars)]
pD <- ggplot(im, aes(spearman_rho, term, fill = spearman_rho)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = txt), hjust = -0.1, size = 2.8) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, guide = "none") +
  scale_x_continuous(limits = c(0, 0.85)) +
  labs(x = "Spearman rho with module score (TCGA-CSCC)", y = NULL, title = "CSCC ITGB1 module tracks an inflammatory TME programme") +
  theme_bw(base_size = 9.5) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        plot.title = element_text(face = "bold", size = 10.5), axis.text = element_text(color = "black", size = 8.5))
p <- (pA + pB) / (pC + pD) + plot_layout(heights = c(1.15, 1)) + plot_annotation(tag_levels = "A")
ggsave(file.path(outdir, "Fig5_downstream_chain.pdf"), p, width = 14, height = 11.2, device = cairo_pdf)
ggsave(file.path(outdir, "Fig5_downstream_chain.png"), p, width = 14, height = 11.2, dpi = 300)
cat("saved Fig5\n")