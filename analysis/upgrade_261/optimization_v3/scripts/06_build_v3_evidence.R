# 06_build_v3_evidence.R
# Append v3 optimization results to the v2 evidence table (new file; never touches v1/v2).
suppressPackageStartupMessages(library(data.table))
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
v2_file <- file.path(up, "optimization_v2", "06_integration_v2", "tables", "edge_evidence_table_v2.csv")
v3 <- file.path(up, "optimization_v3")
out_dir <- file.path(v3, "06_integration_v3", "tables"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ev <- fread(v2_file, colClasses = "character")
ev[, `:=`(v3_status = "retained_v2", v3_note = "")]
fmt <- function(x, d = 3) formatC(as.numeric(x), format = "f", digits = d)
fmtp <- function(x) formatC(as.numeric(x), format = "g", digits = 3)
add_rows <- list()
add <- function(...) {
  z <- data.table(..., v3_status = "added_v3", v3_note = "")
  add_rows[[nrow(z) + length(add_rows) + 1]] <<- z
}

# 1) Firth Cox OS key rows
fr <- fread(file.path(v3, "01_firth_cox", "tables", "tcga_firth_cox_summary.csv"))
sel <- list(
  c("SCC", "ITGB1", "target_expr"), c("SCC", "ITGB1", "module_pos"), c("SCC", "ITGB1", "MP_Score"),
  c("ADC", "ARPC1B", "target_expr"), c("ADC", "ARPC1B", "module_pos"), c("ADC", "ARPC1B", "MP_Score"),
  c("ADC", "ACTR2", "target_expr"), c("ADC", "ITGB1", "target_expr")
)
for (x in sel) {
  r <- fr[subtype == x[1] & target == x[2] & score == x[3] & endpoint == "OS"]
  if (nrow(r) == 0) next
  note <- sprintf("Comparable to ordinary Cox (v2 HR=%s, P=%s); Firth does not correct PH violation if present.",
                  fmt(r$HR_adj_v2), fmtp(r$P_adj_v2))
  add(layer = "v3 Firth Cox", subtype = x[1], target = x[2], from_node = r$score,
      to_node = "OS", evidence_type = "Firth penalized multivariable Cox",
      metric = "adjusted HR per SD (95% CI), P_firth",
      value = fmt(r$HR_firth), statistic = paste0(fmt(r$CI_low_firth), "-", fmt(r$CI_high_firth)),
      fdr_or_p = paste0("P=", fmtp(r$P_firth)), source_file = "optimization_v3/01_firth_cox/tables/tcga_firth_cox_summary.csv",
      notes = note, v2_status = "", v2_note = "")
}

# 2) BRD mapping rows
map_dir <- file.path(v3, "02_brd_mapping", "tables")
cov <- fread(file.path(map_dir, "clean_drug_mapping_coverage.csv"))
for (f in c("clean_drug_top500_CSCC_meta_Tumor_vs_Normal_mapped.csv",
            "clean_drug_top500_ADC_meta_v2_clean_Tumor_vs_Normal_mapped.csv")) {
  d <- fread(file.path(map_dir, f)); d <- d[order(rank)]
  top1 <- d[rank == 0]
  sub <- ifelse(grepl("CSCC", f), "CSCC", "ADC")
  add(layer = "v3 Drug mapping", subtype = sub, target = "DrugReflector", from_node = "signature",
      to_node = top1$compound_name, evidence_type = "BRD ID -> Broad Drug Repurposing Hub annotation",
      metric = "Top1 compound (logit, phase, MOA)", value = fmt(top1$logit),
      statistic = paste0(top1$brd_id, " | ", top1$clinical_phase, " | ", top1$moa),
      fdr_or_p = "", source_file = paste0("optimization_v3/02_brd_mapping/tables/", f),
      notes = paste0("mapped=", sum(as.logical(d$mapped)), "/", nrow(d), " in top500 list; computational priority only"),
      v2_status = "", v2_note = "")
}
r3 <- fread(file.path(map_dir, "clean_drug_top500_ADC_meta_v2_clean_Tumor_vs_Normal_mapped.csv"))[rank == 2]
add(layer = "v3 Drug mapping", subtype = "ADC", target = "DrugReflector", from_node = "signature",
    to_node = r3$compound_name, evidence_type = "BRD ID -> compound annotation", metric = "Rank 3 compound (logit)",
    value = fmt(r3$logit), statistic = paste0(r3$brd_id, " | ", r3$clinical_phase, " | ", r3$moa),
    fdr_or_p = "", source_file = "optimization_v3/02_brd_mapping/tables/clean_drug_top500_ADC_meta_v2_clean_Tumor_vs_Normal_mapped.csv",
    notes = "JAK inhibitor class appears at rank 1 and rank 3 in clean ADC Tumor-vs-Normal", v2_status = "", v2_note = "")
u <- fread(file.path(map_dir, "brd_union_annotation.csv"))
add(layer = "v3 Drug mapping", subtype = "both", target = "DrugReflector", from_node = "BRD union",
    to_node = "Repurposing Hub 2020", evidence_type = "Mapping coverage audit",
    metric = "unique BRDs; mapped; mapped%", value = paste0(nrow(u), "; ", sum(as.logical(u$mapped)), "; ",
    sprintf("%.1f%%", 100 * mean(as.logical(u$mapped)))),
    statistic = "", fdr_or_p = "", source_file = "optimization_v3/02_brd_mapping/tables/brd_union_annotation.csv",
    notes = "Unmapped BRDs are outside the 2020 Broad Repurposing Hub release; no claim for their names", v2_status = "", v2_note = "")

# 3) Module calibration
sc <- fread(file.path(v3, "03_module_calibration", "tables", "scTAM_random_set_calibration.csv"))
for (i in seq_len(nrow(sc))) {
  r <- sc[i]
  add(layer = "v3 module calibration", subtype = r$subtype, target = sub("_.*$", "", r$dataset_target),
      from_node = r$module, to_node = "scTAM donor-level Treat vs Control",
      evidence_type = "Expression-matched random gene-set calibration (500 sets)",
      metric = "observed donor diff; empirical P_abs", value = fmt(r$observed_donor_diff, 4),
      statistic = paste0("null mean ", fmt(r$null_mean_diff, 4), ", SD ", fmt(r$null_sd_diff, 4)),
      fdr_or_p = paste0("P_emp=", fmtp(r$empirical_P_abs), "; Welch P=", fmtp(r$observed_welch_P)),
      source_file = "optimization_v3/03_module_calibration/tables/scTAM_random_set_calibration.csv",
      notes = paste0("n_genes=", r$n_genes_in_bg, "; empirical P is vs expression-matched random sets; donor-level Welch P remains the primary inference"),
      v2_status = "", v2_note = "")
}
tc <- fread(file.path(v3, "03_module_calibration", "tables", "tcga_module_random_calibration.csv"))
for (i in seq_len(nrow(tc))) {
  r <- tc[i]
  add(layer = "v3 module calibration", subtype = r$subtype, target = r$target, from_node = r$module,
      to_node = "TCGA OS adjusted HR", evidence_type = "Expression-matched random gene-set calibration (200 sets)",
      metric = "observed HR (mean-z); empirical P_abs", value = fmt(r$observed_HR_meanZ),
      statistic = paste0("null median HR ", fmt(r$null_median_HR), " (", fmt(r$null_HR_q025), "-", fmt(r$null_HR_q975), ")"),
      fdr_or_p = paste0("P_emp=", fmtp(r$empirical_P_abs)),
      source_file = "optimization_v3/03_module_calibration/tables/tcga_module_random_calibration.csv",
      notes = paste0("n=", r$n, "; events=", r$events, "; mean-z module calibration, not ssGSEA"),
      v2_status = "", v2_note = "")
}

# 4) CellChat permutation
lr <- fread(file.path(v3, "04_cellchat_perm_network", "tables", "cellchat_donor_permutation_LR.csv"))
keep_pairs <- c("CSF1__CSF1R", "ANGPTL4__ITGA5_ITGB1", "ANGPTL4__ITGB1", "MIF__CD74_CD44", "TOTAL_top_LR")
for (i in seq_len(nrow(lr))) {
  if (!(lr$pair_id[i] %in% keep_pairs)) next
  r <- lr[i]
  add(layer = "v3 CellChat permutation", subtype = r$subtype, target = r$ligand,
      from_node = r$ligand, to_node = r$receptor, evidence_type = "Donor-label exact permutation of pseudobulk LR score",
      metric = "Treat-Control donor difference; exact permutation P", value = fmt(r$donor_diff, 4),
      statistic = paste0("Treat ", fmt(r$donor_mean_Treat, 4), " vs Control ", fmt(r$donor_mean_Control, 4),
                         "; Welch P=", fmtp(r$welch_P)),
      fdr_or_p = paste0("P_perm=", fmtp(r$exact_perm_P), "; FDR=", ifelse(is.na(r$FDR_perm_within_subtype), "NA", fmtp(r$FDR_perm_within_subtype))),
      source_file = "optimization_v3/04_cellchat_perm_network/tables/cellchat_donor_permutation_LR.csv",
      notes = paste0("nT=", r$n_donors_Treat, ", nC=", r$n_donors_Control, "; all cells; donor-level pseudobulk LR score"),
      v2_status = "", v2_note = "")
}

# 5) Network stability
st <- fread(file.path(v3, "04_cellchat_perm_network", "tables", "network_subnetwork_stability_summary.csv"))
for (i in seq_len(nrow(st))) {
  r <- st[i]
  add(layer = "v3 network stability", subtype = r$subtype, target = "WT consensus", from_node = "10 PCNet subnetworks",
      to_node = "tensor CP consensus", evidence_type = "Subnetwork stability audit (top 50k edges)",
      metric = "median Jaccard; median Spearman", value = paste0(fmt(r$median_jaccard_top50k, 3), "; ", fmt(r$median_spearman_common, 3)),
      statistic = paste0("Jaccard range ", fmt(r$min_jaccard_top50k, 3), "-", fmt(r$max_jaccard_top50k, 3),
                         "; Spearman range ", fmt(r$min_spearman_common, 3), "-", fmt(r$max_spearman_common, 3)),
      fdr_or_p = "", source_file = "optimization_v3/04_cellchat_perm_network/tables/network_subnetwork_stability_summary.csv",
      notes = paste0("n_pairs=", r$n_pairs, "; zero-overlap pairs=", r$n_pairs_zero_jaccard_top50k,
                     "; individual subnetworks are heterogeneous, supporting 10-network consensus rather than single-net inference"),
      v2_status = "", v2_note = "")
}
new <- rbindlist(add_rows, fill = TRUE)
new[, v3_note := ""]
all <- rbindlist(list(ev, new), fill = TRUE)
fwrite(all, file.path(out_dir, "edge_evidence_table_v3.csv"))
cat("v2 rows:", nrow(ev), "; v3 added:", nrow(new), "; total:", nrow(all), "\n")