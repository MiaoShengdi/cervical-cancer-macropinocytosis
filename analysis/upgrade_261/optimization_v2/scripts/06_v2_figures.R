# Generate v2 optimization figures (Nature-style, colorblind-friendly, 300 dpi TIF)
suppressPackageStartupMessages({
  library(ggplot2)
  library(data.table)
  library(patchwork)
  library(scales)
})

root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
opt <- file.path(up, "optimization_v2")
out_dir <- file.path(opt, "06_integration_v2", "figures")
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

save_fig <- function(p, name, w = 7, h = 5) {
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(out_dir, paste0(name, ".tif")), p, width = w, height = h, dpi = 300, compression = "lzw")
  cat("Saved", name, "\n")
}

# ============ Fig V2-1: Bulk gene-level meta ============
meta <- fread(file.path(opt, "01_bulk_gene_level_meta", "tables", "candidate_recovery_meta.csv"))
meta[, gene := factor(gene, levels = c("ITGB1", "ARPC1B", "ACTR2"))]
meta[, label_lab := factor(label,
  levels = c("CSCC_primary", "ADC_discovery_GSE39001_GSE6473", "ADC_extended_with_GSE145372", "CSCC_with_GPL6244_sensitivity"),
  labels = c("CSCC primary\n(3 cohorts)", "ADC discovery\n(GSE39001+GSE6473)", "ADC extended\n(+GSE145372)", "CSCC + GPL6244\n(sensitivity)"))]
meta[, use_random := !is.na(logFC_random) & !is.na(SE_random)]
meta[, logFC_plot := ifelse(use_random, logFC_random, logFC_fixed)]
meta[, SE_plot := ifelse(use_random, SE_random, SE_fixed)]
meta[, P_plot := ifelse(use_random, P_random, P_fixed)]
meta[, method := ifelse(use_random, "Random-effects (DL)", "Fixed-effect (k=1)")]
meta[, ci_low := logFC_plot - 1.96 * SE_plot]
meta[, ci_high := logFC_plot + 1.96 * SE_plot]
meta[, p_lab := paste0("k=", k, ", P=", formatC(P_plot, format = "e", digits = 1))]

pA <- ggplot(meta, aes(x = logFC_plot, y = gene, colour = gene, shape = method)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey55", linewidth = 0.4) +
  geom_segment(aes(x = ci_low, xend = ci_high, y = gene, yend = gene), linewidth = 0.7) +
  geom_point(size = 2.4) +
  geom_text(aes(label = p_lab), colour = "grey15", size = 2.4, vjust = -1.05) +
  facet_grid(label_lab ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = pal[c(1, 2, 3)]) +
  scale_shape_manual(values = c(16, 17)) +
  labs(x = "Meta-analysis logFC (95% CI)", y = NULL, colour = "Gene", shape = NULL,
       title = "Bulk gene-level meta-analysis", subtitle = "Per-cohort limma followed by inverse-variance fixed / DerSimonian-Laird random effects") +
  coord_cartesian(clip = "off") +
  theme(legend.box = "vertical", panel.grid.major.y = element_blank(),
        strip.text.y = element_text(angle = 0, hjust = 0, face = "bold", size = 8.5),
        panel.spacing.y = unit(0.35, "lines"))

# per-cohort limma tile
res_dir <- file.path(opt, "01_bulk_gene_level_meta", "results")
fs <- list.files(res_dir, pattern = "_limma\\.csv$", full.names = TRUE)
cohort_names <- sub("_limma\\.csv$", "", basename(fs))
pc <- rbindlist(lapply(seq_along(fs), function(i) {
  d <- fread(fs[i])
  d <- d[gene %in% c("ITGB1", "ARPC1B", "ACTR2")]
  if (nrow(d) == 0) return(NULL)
  d[, cohort := cohort_names[i]]
  d[, .(gene, logFC, P, adj.P, cohort)]
}))
pc[, gene := factor(gene, levels = c("ITGB1", "ARPC1B", "ACTR2"))]
pc[, cohort := factor(cohort, levels = c("GSE39001_CSCC", "GSE9750_CSCC", "GSE7803_CSCC", "GSE6473_CSCC", "GSE39001_GPL6244_CSCC_sens", "GSE39001_ADC", "GSE6473_ADC", "GSE145372_ADC"))]
pc[, star := ifelse(adj.P < 0.05, "*", "")]
pB <- ggplot(pc, aes(x = cohort, y = gene, fill = logFC)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = star), size = 4, vjust = 0.75, colour = "black") +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", midpoint = 0,
                       limits = c(-1.5, 1.5), oob = squish, name = "limma logFC") +
  labs(x = NULL, y = NULL, title = "Per-cohort differential expression",
       subtitle = "Tile colour = logFC; * = BH adj.P < 0.05") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1), panel.grid = element_blank())

p1 <- (pA / pB) + plot_layout(heights = c(2.0, 1)) + plot_annotation(tag_levels = "A")
save_fig(p1, "FigV2_1_bulk_gene_level_meta", w = 8.6, h = 9.6)

# ============ Fig V2-2: scTAM donor-level ============
specs2 <- list(
  list(id = "SCC_ITGB1", file = file.path(up, "04_downstream_chain", "results", "scTAM_SCC_ITGB1_module_scores_cells.csv.gz"), lab = "CSCC · ITGB1", mod_col = "module_pos"),
  list(id = "ADC_ARPC1B", file = file.path(up, "04_downstream_chain", "results", "scTAM_ADC_ARPC1B_module_scores_cells.csv.gz"), lab = "ADC · ARPC1B", mod_col = "module_pos"),
  list(id = "ADC_ACTR2", file = file.path(up, "04_downstream_chain", "results", "scTAM_ADC_ACTR2_module_scores_cells.csv.gz"), lab = "ADC · ACTR2", mod_col = "module_pos")
)
dl <- rbindlist(lapply(specs2, function(sp) {
  d <- fread(sp$file)
  d[, donor := sub("_.*$", "", cell)]
  # donor id is Type.GSM; keep Type and donor
  long <- melt(d, id.vars = c("donor", "Type"), measure.vars = c(sp$mod_col, "target_expr", "MP_Score"),
               variable.name = "readout", value.name = "score")
  dm <- long[, .(donor_mean = mean(score, na.rm = TRUE)), by = .(readout, Type, donor)]
  dm[, dataset_target := sp$id]
  dm[, panel_lab := sp$lab]
  dm
}))
dl[, readout := factor(readout, levels = c("module_pos", "target_expr", "MP_Score"),
                       labels = c("Module score", "Target expression", "MP score"))]
dl[, panel_lab := factor(panel_lab, levels = c("CSCC · ITGB1", "ADC · ARPC1B", "ADC · ACTR2"))]
dl[, Type := factor(Type, levels = c("Control", "Treat"))]

mod_sum <- fread(file.path(opt, "02_scTAM_donor", "tables", "scTAM_donor_level_summary.csv"))[module == "module_pos"]
tmp_sum <- fread(file.path(opt, "02_scTAM_donor", "tables", "scTAM_donor_target_MP_summary.csv"))
lab_map <- c(SCC_ITGB1 = "CSCC · ITGB1", ADC_ARPC1B = "ADC · ARPC1B", ADC_ACTR2 = "ADC · ACTR2")
ann_list <- list()
for (id in c("SCC_ITGB1", "ADC_ARPC1B", "ADC_ACTR2")) {
  pl <- lab_map[[id]]
  ms <- mod_sum[dataset_target == id]
  ann_list[[paste0(id, "_mod")]] <- data.table(dataset_target = id, panel_lab = pl, readout = "Module score",
    lab = sprintf("Welch P=%.3f\nLMM LRT P=%.3f", ms$welch_t_P, ms$lmm_LRT_P))
  for (r in c("target_expr", "MP_Score")) {
    ts <- tmp_sum[dataset_target == paste0("scTAM_", id) & readout == r]
    ann_list[[paste0(id, "_", r)]] <- data.table(dataset_target = id, panel_lab = pl,
      readout = ifelse(r == "target_expr", "Target expression", "MP score"),
      lab = sprintf("Welch P=%.3f", ts$welch_t_P))
  }
}
ann <- rbindlist(ann_list)
ann[, readout := factor(readout, levels = c("Module score", "Target expression", "MP score"))]
ann[, panel_lab := factor(panel_lab, levels = c("CSCC · ITGB1", "ADC · ARPC1B", "ADC · ACTR2"))]

p2 <- ggplot(dl, aes(x = Type, y = donor_mean, fill = Type)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.25, colour = "grey35", linewidth = 0.35) +
  geom_point(aes(colour = Type), position = position_jitter(width = 0.08, height = 0), size = 1.7) +
  geom_text(data = ann, aes(x = 1.5, y = Inf, label = lab), inherit.aes = FALSE,
            vjust = 1.15, size = 2.35, lineheight = 0.95) +
  facet_grid(readout ~ panel_lab, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.22))) +
  scale_fill_manual(values = c(Control = "#56B4E9", Treat = "#D55E00")) +
  scale_colour_manual(values = c(Control = "#0072B2", Treat = "#D55E00")) +
  labs(x = NULL, y = "Donor-level mean score", title = "scTAM donor-level pseudobulk analysis",
       subtitle = "Each point = one donor (SCC: 5 Treat vs 4 Control; ADC: 6 Treat vs 4 Control); box = donor means") +
  theme(legend.position = "none", panel.spacing.x = unit(0.8, "lines"), panel.spacing.y = unit(0.8, "lines"))
save_fig(p2, "FigV2_2_scTAM_donor_level", w = 7.6, h = 7.4)

# ============ Fig V2-3: TCGA multivariable Cox ============
cox <- fread(file.path(opt, "03_tcga_multivariable", "tables", "tcga_multivariable_cox_summary.csv"))[endpoint == "OS"]
keep <- data.table(
  subtype = c("SCC","SCC","SCC","ADC","ADC","ADC","ADC","ADC","ADC","ADC"),
  target = c("ITGB1","ITGB1","ITGB1","ARPC1B","ARPC1B","ARPC1B","ACTR2","ACTR2","ITGB1","ITGB1"),
  score = c("target_expr","module_pos","MP_Score","target_expr","module_pos","MP_Score","target_expr","module_pos","target_expr","module_pos")
)
cox_sel <- merge(cox, keep, by = c("subtype", "target", "score"), all = FALSE)
cox_sel[, row_lab := paste0(subtype, " · ", target, " · ", score)]
cox_sel[, row_lab := factor(row_lab, levels = rev(row_lab[order(subtype, target, score)]))]
cox_sel[, cohort_lab := ifelse(subtype == "SCC", "CSCC (n=184, 43 events)", "ADC (n=37, 9 events)")]
cox_sel[, hr_lab := sprintf("%.2f (%.2f–%.2f), P=%s, PH P=%.2f", HR_adj, CI_low_adj, CI_high_adj, formatC(P_adj, format = "e", digits = 1), PH_P_score)]

p3a <- ggplot(cox_sel, aes(x = HR_adj, y = row_lab, colour = subtype)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey55", linewidth = 0.4) +
  geom_segment(aes(x = CI_low_adj, xend = CI_high_adj, y = row_lab, yend = row_lab), linewidth = 0.7) +
  geom_point(size = 2.4) +
  geom_text(aes(x = 18, label = hr_lab), colour = "grey15", size = 2.25, hjust = 0) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4), limits = c(0.45, 200)) +
  scale_colour_manual(values = c(SCC = "#0072B2", ADC = "#D55E00")) +
  labs(x = "Adjusted HR (95% CI, log scale)", y = NULL, colour = "Subtype",
       title = "TCGA-CESC overall survival: multivariable Cox",
       subtitle = "Adjusted for age + stage (I–II vs III–IV) + grade (G1–2 vs G3–4); PH = scaled Schoenfeld residual P") +
  coord_cartesian(clip = "off") +
  theme(legend.position = "none", plot.margin = margin(6, 170, 4, 4))

ci <- melt(cox_sel[, .(subtype, target, score, row_lab, C_index_uni, C_index_clinical, C_index_full)],
           id.vars = c("subtype", "target", "score", "row_lab"), variable.name = "model", value.name = "Cindex")
ci[, model := factor(model, levels = c("C_index_uni", "C_index_clinical", "C_index_full"),
                     labels = c("Univariable score", "Clinical only", "Clinical + score"))]
p3b <- ggplot(ci, aes(x = Cindex, y = row_lab, colour = model, shape = model)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "grey55", linewidth = 0.4) +
  geom_point(size = 2.2, position = position_dodge(width = 0.45)) +
  scale_colour_manual(values = c("Univariable score" = "#56B4E9", "Clinical only" = "#E69F00", "Clinical + score" = "#009E73")) +
  scale_shape_manual(values = c(16, 1, 17)) +
  xlim(0.4, 0.9) +
  labs(x = "Harrell's C-index", y = NULL, colour = NULL, shape = NULL,
       title = "Discrimination: clinical vs clinical + score") +
  theme(legend.box = "vertical")

p3 <- p3a / p3b + plot_layout(heights = c(1.35, 1)) + plot_annotation(tag_levels = "A")
save_fig(p3, "FigV2_3_TCGA_multivariable_Cox", w = 9.2, h = 7.8)

# ============ Fig V2-4: DrugReflector leakage check ============
ov <- fread(file.path(opt, "04_drugreflector_clean", "tables", "clean_drug_overlap.csv"))
get_row <- function(a, b) {
  r <- ov[(signature_A == a & signature_B == b) | (signature_A == b & signature_B == a)]
  if (nrow(r) == 0) stop("Missing overlap pair: ", a, " vs ", b)
  r[1]
}
pairs <- list(
  list(a = "ADC_meta_old_with_GSE145372_Tumor_vs_Normal", b = "GSE145372_external_Tumor_vs_Normal", lab = "Old ADC meta vs GSE145372\n(previously called independent)"),
  list(a = "ADC_meta_v2_clean_Tumor_vs_Normal", b = "GSE145372_external_Tumor_vs_Normal", lab = "Clean ADC meta vs GSE145372\n(no overlap)"),
  list(a = "CSCC_meta_Tumor_vs_Normal", b = "ADC_meta_v2_clean_Tumor_vs_Normal", lab = "CSCC meta vs clean ADC meta"),
  list(a = "ADC_meta_old_with_GSE145372_Tumor_vs_Normal", b = "ADC_meta_v2_clean_Tumor_vs_Normal", lab = "Old ADC meta vs clean ADC meta")
)
ov_sel <- rbindlist(lapply(pairs, function(x) {
  r <- get_row(x$a, x$b)
  data.table(comparison = x$lab, top30 = r$top30_overlap, top100 = r$top100_overlap, rho = r$logit_spearman_shared)
}))
ov_sel[, comparison := factor(comparison, levels = rev(ov_sel$comparison))]
ov_long <- melt(ov_sel[, .(comparison, top30, top100)], id.vars = "comparison", variable.name = "metric", value.name = "overlap")
ov_long[, metric := factor(metric, levels = c("top30", "top100"), labels = c("Top 30 compounds", "Top 100 compounds"))]

p4a <- ggplot(ov_long, aes(x = comparison, y = overlap, fill = metric)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62) +
  geom_text(aes(label = overlap), position = position_dodge(width = 0.72), vjust = -0.35, size = 2.5) +
  scale_fill_manual(values = c("Top 30 compounds" = "#0072B2", "Top 100 compounds" = "#56B4E9")) +
  labs(x = NULL, y = "Overlapping compounds (n)", fill = NULL,
       title = "DrugReflector overlap before vs after removing GSE145372 from ADC meta") +
  coord_flip() + ylim(0, 62)

p4b <- ggplot(ov_sel, aes(x = rho, y = comparison)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey55", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = rho, y = comparison, yend = comparison), linewidth = 0.7, colour = "grey35") +
  geom_point(size = 2.8, colour = "#D55E00") +
  geom_text(aes(label = sprintf("%.3f", rho)), hjust = -0.25, size = 2.6, colour = "grey15") +
  scale_x_continuous(limits = c(0, 0.75)) +
  labs(x = "Spearman rho of shared-compound logits", y = NULL,
       title = "Direction/rank concordance") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

p4 <- p4a / p4b + plot_layout(heights = c(1.25, 1)) + plot_annotation(tag_levels = "A")
save_fig(p4, "FigV2_4_DrugReflector_leakage_clean", w = 8.0, h = 6.8)

# ============ Fig V2-5: NicheNet prior ligand activity ============
ni_dir <- file.path(opt, "05_nichenet", "results")
act_scc <- fread(file.path(ni_dir, "nichenet_ligand_activity_SCC_ITGB1_perturb_sig.csv"))
act_adc <- fread(file.path(ni_dir, "nichenet_ligand_activity_ADC_ARPC1B_perturb_sig.csv"))
top_scc <- head(act_scc[order(-activity_pearson)], 12)
top_adc <- head(act_adc[order(-activity_pearson)], 12)

mk_act <- function(d, title, col) {
  d[, ligand := factor(ligand, levels = rev(ligand[order(activity_pearson)]))]
  ggplot(d, aes(x = activity_pearson, y = ligand)) +
    geom_segment(aes(x = 0, xend = activity_pearson, y = ligand, yend = ligand), colour = col, linewidth = 0.6) +
    geom_point(colour = col, size = 2.5) +
    labs(x = "Prior-based ligand activity (Pearson r)", y = NULL, title = title) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.08)))
}
p5a <- mk_act(top_scc, "CSCC · ITGB1 downstream program", "#0072B2")
p5b <- mk_act(top_adc, "ADC · ARPC1B downstream program", "#D55E00")

lr_scc <- fread(file.path(ni_dir, "nichenet_top_ligand_lr_pairs_SCC_ITGB1_perturb_sig.csv"))
lr_adc <- fread(file.path(ni_dir, "nichenet_top_ligand_lr_pairs_ADC_ARPC1B_perturb_sig.csv"))
lr_scc_top <- unique(lr_scc[ligand == "CSF1", .(ligand, receptor, sender_cells, receptor_mac_mean, max_sender_mean)], by = "receptor")
lr_scc_top <- head(lr_scc_top[order(-receptor_mac_mean)], 6)
lr_adc_top <- unique(lr_adc[ligand == "ANGPTL4", .(ligand, receptor, sender_cells, receptor_mac_mean, max_sender_mean)], by = "receptor")
lr_adc_top <- head(lr_adc_top[order(-receptor_mac_mean)], 6)

mk_lr <- function(d, title, col) {
  d[, pair := paste0(ligand, " → ", receptor)]
  d[, pair := factor(pair, levels = rev(pair[order(receptor_mac_mean)]))]
  ggplot(d, aes(x = receptor_mac_mean, y = pair)) +
    geom_segment(aes(x = 0, xend = receptor_mac_mean, y = pair, yend = pair), colour = col, linewidth = 0.6) +
    geom_point(colour = col, size = 2.5) +
    labs(x = "Macrophage receptor mean expression", y = NULL, title = title,
         subtitle = paste0("Sender: ", d$sender_cells[1])) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.08)))
}
p5c <- mk_lr(lr_scc_top, "CSF1 → macrophage receptors (CSCC)", "#0072B2")
p5d <- mk_lr(lr_adc_top, "ANGPTL4 → macrophage receptors (ADC)", "#D55E00")

p5 <- (p5a | p5b) / (p5c | p5d) + plot_annotation(tag_levels = "A")
save_fig(p5, "FigV2_5_NicheNet_ligand_activity", w = 9.2, h = 7.8)

cat("All v2 figures saved to", out_dir, "\n")