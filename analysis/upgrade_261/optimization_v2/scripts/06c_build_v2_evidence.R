# Build v2 evidence table (old v1 rows retained and flagged; v2 rows appended)
suppressPackageStartupMessages(library(data.table))
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
opt <- file.path(up, "optimization_v2")
out_dir <- file.path(opt, "06_integration_v2", "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

old <- fread(file.path(up, "06_integration", "tables", "edge_evidence_table.csv"), colClasses = "character")
old[, v2_status := "retained"]
old[, v2_note := ""]
old[layer == "04 scTAM downstream", `:=`(v2_status = "superseded",
  v2_note = "Cell-level Wilcoxon pseudo-replication; replaced by v2 donor-level pseudobulk/LMM rows.")]
old[layer == "04 TCGA Cox" & evidence_type == "univariate Cox per SD", `:=`(v2_status = "supplemented",
  v2_note = "Univariable Cox only; v2 adds age/stage/grade-adjusted multivariable Cox, PH test, C-index and timeROC.")]
old[layer == "05 DrugReflector (computational)" & grepl("^ADC meta v-score", metric), `:=`(v2_status = "superseded",
  v2_note = "Old ADC meta included GSE145372; replaced by clean ADC meta (GSE39001+GSE6473) and separate GSE145372 external signature.")]
old[layer == "05 DrugReflector (computational)" & grepl("^ADC GSE145372 v-score", metric), `:=`(v2_status = "retained_external",
  v2_note = "Keep as small external set (4 ADC vs 4 Normal), not independent validation of a meta-analysis that included it.")]

new_rows <- list()
add <- function(layer, subtype, target, from_node, to_node, evidence_type, metric, value, statistic = "", p = "", source_file = "", notes = "", v2_note = "") {
  new_rows[[length(new_rows) + 1]] <<- data.table(
    layer = layer, subtype = subtype, target = target, from_node = from_node, to_node = to_node,
    evidence_type = evidence_type, metric = metric, value = as.character(value), statistic = as.character(statistic),
    fdr_or_p = as.character(p), source_file = source_file, notes = notes,
    v2_status = "new_v2", v2_note = v2_note)
}

# --- Bulk gene-level meta ---
bm <- fread(file.path(opt, "01_bulk_gene_level_meta", "tables", "candidate_recovery_meta.csv"))
for (i in seq_len(nrow(bm))) {
  r <- bm[i]
  st <- ifelse(grepl("^CSCC", r$label), "CSCC", "ADC")
  use_r <- !is.na(r$logFC_random) && !is.na(r$SE_random)
  lfc <- ifelse(use_r, r$logFC_random, r$logFC_fixed)
  pval <- ifelse(use_r, r$P_random, r$P_fixed)
  padj <- ifelse(use_r, r$adj.P_random, r$adj.P_fixed)
  add("01b Bulk gene-level meta (v2)", st, r$gene, "Normal", "Tumor",
      "Per-cohort limma + inverse-variance fixed / DL random-effects meta",
      paste0("meta logFC (", r$label, ")"), round(lfc, 4),
      paste0("k=", r$k, "; SE=", signif(ifelse(use_r, r$SE_random, r$SE_fixed), 3), "; I2=", round(r$I2, 1)),
      paste0("P=", signif(pval, 3), "; adj.P=", signif(padj, 3)),
      "optimization_v2/01_bulk_gene_level_meta/tables/candidate_recovery_meta.csv",
      paste0("cohorts=", r$cohorts, "; method=", ifelse(use_r, "random-effects (DL)", "fixed-effect k=1")),
      "Gene-level meta with probe rescue resolves ITGB1/ACTR2 coverage lost in 5,562-gene merged background.")
}

# --- scTAM donor-level ---
sm <- fread(file.path(opt, "02_scTAM_donor", "tables", "scTAM_donor_level_summary.csv"))
for (i in seq_len(nrow(sm))) {
  r <- sm[i]
  add("02b scTAM donor-level (v2)", ifelse(grepl("^SCC", r$dataset_target), "CSCC", "ADC"), r$dataset_target,
      "Control", "Treat", "Donor-level pseudobulk + Welch / exact permutation / LMM",
      paste0(r$module, " donor-level score difference"), round(r$donor_diff, 4),
      paste0("Welch P=", signif(r$welch_t_P, 3), "; exact Wilcox P=", signif(r$wilcox_donor_P, 3),
             "; exact perm P=", signif(r$exact_permutation_P, 3), "; LMM beta=", round(r$lmm_beta_Treat_vs_Control, 4),
             "; LMM LRT P=", signif(r$lmm_LRT_P, 3)),
      paste0("Welch P=", signif(r$welch_t_P, 3), "; LMM LRT P=", signif(r$lmm_LRT_P, 3)),
      "optimization_v2/02_scTAM_donor/tables/scTAM_donor_level_summary.csv",
      paste0("donors: Treat=", r$n_donors_Treat, ", Control=", r$n_donors_Control,
             "; cell-level Wilcox P=", signif(r$cell_level_wilcox_P, 3), " (pseudo-replicated, not used for inference)"),
      "Donor-level inference supersedes cell-level P-values.")
}
tm <- fread(file.path(opt, "02_scTAM_donor", "tables", "scTAM_donor_target_MP_summary.csv"))
for (i in seq_len(nrow(tm))) {
  r <- tm[i]
  add("02b scTAM donor-level (v2)", ifelse(grepl("SCC", r$dataset_target), "CSCC", "ADC"), sub("^scTAM_", "", r$dataset_target),
      "Control", "Treat", "Donor-level pseudobulk Welch test",
      paste0(r$readout, " donor mean difference"), round(r$donor_diff, 4),
      paste0("Welch P=", signif(r$welch_t_P, 3), "; exact perm P=", signif(r$exact_permutation_P, 3),
             "; Treat=", round(r$donor_mean_Treat, 3), "; Control=", round(r$donor_mean_Control, 3)),
      paste0("Welch P=", signif(r$welch_t_P, 3), "; exact perm P=", signif(r$exact_permutation_P, 3)),
      "optimization_v2/02_scTAM_donor/tables/scTAM_donor_target_MP_summary.csv",
      paste0("donors: Treat=", r$n_donors_Treat, ", Control=", r$n_donors_Control),
      "Target/MP donor-level readout; shows direction is not uniformly higher in Treat.")
}

# --- TCGA multivariable Cox ---
tc <- fread(file.path(opt, "03_tcga_multivariable", "tables", "tcga_multivariable_cox_summary.csv"))
keep_keys <- c("SCC|ITGB1|target_expr|OS", "SCC|ITGB1|module_pos|OS", "SCC|ITGB1|MP_Score|OS",
               "ADC|ARPC1B|target_expr|OS", "ADC|ARPC1B|module_pos|OS", "ADC|ARPC1B|MP_Score|OS",
               "ADC|ACTR2|target_expr|OS", "ADC|ACTR2|module_pos|OS",
               "ADC|ITGB1|target_expr|OS", "ADC|ITGB1|module_pos|OS")
for (i in seq_len(nrow(tc))) {
  r <- tc[i]
  key <- paste(r$subtype, r$target, r$score, r$endpoint, sep = "|")
  if (!(key %in% keep_keys)) next
  add("03b TCGA multivariable Cox (v2)", r$subtype, r$target, r$score, r$endpoint,
      "Age + stage + grade adjusted Cox (complete-case)",
      paste0(r$endpoint, " adjusted HR per SD"), round(r$HR_adj, 3),
      paste0("CI ", round(r$CI_low_adj, 3), "-", round(r$CI_high_adj, 3),
             "; n=", r$n, ", events=", r$events, "; C_full=", round(r$C_index_full, 3),
             "; C_clin=", round(r$C_index_clinical, 3), "; deltaC=", round(r$delta_C, 3),
             "; LRT P=", signif(r$LRT_P_added, 3), "; PH P=", signif(r$PH_P_score, 3)),
      paste0("P_adj=", signif(r$P_adj, 3), "; PH P=", signif(r$PH_P_score, 3)),
      "optimization_v2/03_tcga_multivariable/tables/tcga_multivariable_cox_summary.csv",
      paste0("AUC24 full=", round(r$AUC_24m_full, 3), "; FDR within subtype/endpoint=", signif(r$FDR_adj_within_subtype_endpoint, 3)),
      "ADC models have 9 OS events; PH violation for MP_Score/module_pos requires cautious interpretation.")
}

# --- DrugReflector clean ---
dr <- fread(file.path(opt, "04_drugreflector_clean", "tables", "clean_drug_runs_summary.csv"))
want <- c("CSCC_meta_Tumor_vs_Normal", "ADC_meta_v2_clean_Tumor_vs_Normal", "ADC_meta_v2_clean_Normal_vs_Tumor",
          "GSE145372_external_Tumor_vs_Normal", "GSE145372_external_Normal_vs_Tumor")
for (s in want) {
  r <- dr[signature == s][1]
  add("05b DrugReflector clean (v2)", ifelse(grepl("^CSCC", s), "CSCC", "ADC"), "drug_priority",
      s, "top-ranked compound", "DrugReflector ensemble (3-fold, CPU)",
      "top1 compound and logit", paste0(r$top1, " (logit=", round(r$top1_logit, 3), ")"),
      paste0("top2=", r$top2, "; top3=", r$top3),
      paste0("top1_prob=", signif(r$top1_prob, 3)),
      "optimization_v2/04_drugreflector_clean/tables/clean_drug_runs_summary.csv",
      paste0("top10=", r$top10, "; BRD ID only, no compound-name mapping"),
      ifelse(s == "ADC_meta_v2_clean_Tumor_vs_Normal", "Clean ADC meta excludes GSE145372 (GSE39001+GSE6473).", "Separate clean or external signature."))
}
ov <- fread(file.path(opt, "04_drugreflector_clean", "tables", "clean_drug_overlap.csv"))
get_ov <- function(a, b) {
  r <- ov[(signature_A == a & signature_B == b) | (signature_A == b & signature_B == a)]
  r[1]
}
pairs <- list(
  c("ADC_meta_old_with_GSE145372_Tumor_vs_Normal", "GSE145372_external_Tumor_vs_Normal", "Old ADC meta vs GSE145372 (leaked)"),
  c("ADC_meta_v2_clean_Tumor_vs_Normal", "GSE145372_external_Tumor_vs_Normal", "Clean ADC meta vs GSE145372"),
  c("CSCC_meta_Tumor_vs_Normal", "ADC_meta_v2_clean_Tumor_vs_Normal", "CSCC meta vs clean ADC meta"),
  c("ADC_meta_old_with_GSE145372_Tumor_vs_Normal", "ADC_meta_v2_clean_Tumor_vs_Normal", "Old ADC meta vs clean ADC meta")
)
for (p in pairs) {
  r <- get_ov(p[1], p[2])
  add("05b DrugReflector clean (v2)", "CSCC/ADC", "drug_overlap", p[1], p[2], "Top-k overlap / shared-logit Spearman",
      "Top30 / Top100 overlap; shared-logit Spearman rho",
      paste0("Top30=", r$top30_overlap, "; Top100=", r$top100_overlap, "; rho=", round(r$logit_spearman_shared, 3)),
      paste0("shared_n=", r$shared_n), "", "optimization_v2/04_drugreflector_clean/tables/clean_drug_overlap.csv",
      p[3], "Removing GSE145372 from ADC meta removes inflated external overlap.")
}

# --- NicheNet prior ligand activity ---
ni_dir <- file.path(opt, "05_nichenet", "results")
for (anal in c("SCC_ITGB1_perturb_sig", "ADC_ARPC1B_perturb_sig")) {
  act <- fread(file.path(ni_dir, paste0("nichenet_ligand_activity_", anal, ".csv")))
  top <- head(act[order(-activity_pearson)], 6)
  for (i in seq_len(nrow(top))) {
    r <- top[i]
    add("05c NicheNet prior ligand activity (v2)", ifelse(grepl("^SCC", anal), "CSCC", "ADC"), anal, r$ligand, "macrophage",
        "NicheNet prior ligand-target regulatory potential + macrophage target set",
        "ligand activity (Pearson r)", round(r$activity_pearson, 4),
        paste0("p_perm=", signif(r$p_perm, 3), "; n_targets=", r$n_targets, "; n_background=", r$n_background),
        paste0("adj.P_perm=", signif(r$p_adj_perm, 3)),
        "optimization_v2/05_nichenet/results/nichenet_ligand_activity_*.csv",
        "Lightweight prior-based scoring (no nichenetr package); expression filter from Treat scRNA; not causal inference.",
        "Send from expressed ligands in non-macrophage cells to macrophage receptor-positive state.")
  }
}
lr_keys <- list(
  list(f = "nichenet_top_ligand_lr_pairs_SCC_ITGB1_perturb_sig.csv", ligand = "CSF1", receptor = "CSF1R", st = "CSCC", target = "SCC_ITGB1_perturb_sig"),
  list(f = "nichenet_top_ligand_lr_pairs_ADC_ARPC1B_perturb_sig.csv", ligand = "ANGPTL4", receptor = "ITGB1", st = "ADC", target = "ADC_ARPC1B_perturb_sig")
)
for (k in lr_keys) {
  d <- fread(file.path(ni_dir, k$f))
  r <- d[ligand == k$ligand & receptor == k$receptor][1]
  add("05c NicheNet prior ligand activity (v2)", k$st, k$target, k$ligand, k$receptor,
      "NicheNet LR prior + macrophage receptor expression",
      "receptor macrophage mean expression", round(r$receptor_mac_mean, 4),
      paste0("sender=", r$sender_cells, "; max_sender_mean=", round(r$max_sender_mean, 3)),
      "", "optimization_v2/05_nichenet/results/nichenet_top_ligand_lr_pairs_*.csv",
      paste0("ligand activity r=", round(r$activity_pearson, 4)), "Candidate sender-receiver axis for follow-up.")
}

out <- rbindlist(c(list(old), new_rows), fill = TRUE)
fwrite(out, file.path(out_dir, "edge_evidence_table_v2.csv"))
cat("Saved", nrow(out), "rows (old:", nrow(old), ", new:", length(new_rows), ") to", out_dir, "\n")
print(table(out$v2_status))