# 03c_liana_consensus.R
# Multi-evidence ligand-receptor consensus (CellChat + expression-gated donor permutation + NicheNet prior)
# Note: liana R package is not available on CRAN in this environment; this implements a transparent
# multi-method gating analysis rather than claiming official LIANA scores.
suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(Matrix)
})
set.seed(20261224)
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
out_dir <- file.path(up, "optimization_v4", "03_ligand_consensus")
tab_dir <- file.path(out_dir, "tables"); dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
log_dir <- file.path(up, "optimization_v4", "logs"); dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(log_dir, "03c_liana_consensus.log"), split = TRUE)
cat("=== LR multi-evidence consensus start:", as.character(Sys.time()), "===\n")

cc_dir <- file.path(up, "03_upstream_regulation", "cellchat")
nic_dir <- file.path(up, "optimization_v2", "05_nichenet", "results")
directions <- c("sender_to_macrophage", "macrophage_to_epithelial")

# ---- 1. candidate pairs from CellChat tables + curated ECM/integrin pairs ----
cc_all <- list()
for (ds in c("SCC", "ADC")) for (grp in c("Treat", "Control")) {
  f <- file.path(cc_dir, paste0("cellchat_", ds, "_", grp, "_all_LR.csv"))
  d <- fread(f)
  d[, `:=`(subtype = ds, group = grp)]
  cc_all[[paste(ds, grp)]] <- d
}
cc <- rbindlist(cc_all, fill = TRUE)

lig_re <- "^(COL[0-9]|LAM[ABC]|FN1$|THBS[0-9]|SPP1$|ANGPTL|TGFB[0-9]|AREG$|HBEGF$|EREG$|FGF2$|CSF1$|CSF3$|BGN$|MIF$|LGALS9$|APP$)"
rec_re <- "(^|_)(ITGA[0-9V]|ITGB[0-9]|SDC[0-9]|CD44|TLR4|CSF1R|CSF3R|EGFR|FGFR[0-9]|TGFBR[0-9]|SIRPA|CD74|CXCR4|ERBB2)$"
cc_rel <- unique(cc[grepl(lig_re, ligand) & grepl(rec_re, receptor),
                    .(ligand, receptor, pathway_name, interaction_name)])
cat("CellChat relevant pairs (union source-target):", nrow(cc_rel), "\n")

manual <- data.frame(
  direction = c(rep("sender_to_macrophage", 23), rep("macrophage_to_epithelial", 15)),
  ligand = c("FN1","FN1","FN1","FN1","FN1","SPP1","SPP1","SPP1","COL1A1","COL1A2","COL1A1","ANGPTL4","ANGPTL4","ANGPTL2","LAMB1","THBS1","THBS1","TGFB1","CSF1","CSF1","CSF3","MIF","BGN",
             "SPP1","SPP1","SPP1","FN1","FN1","FN1","FN1","ANGPTL4","ANGPTL4","AREG","HBEGF","EREG","TGFB1","MIF","LGALS9"),
  receptor = c("ITGA5_ITGB1","ITGAV_ITGB3","CD44","SDC1","SDC4","CD44","ITGA5_ITGB1","ITGAV_ITGB1","CD44","CD44","ITGA1_ITGB1","ITGA5_ITGB1","ITGB1","ITGA5_ITGB1","ITGA6_ITGB1","ITGA3_ITGB1","CD47","TGFBR1_TGFBR2","CSF1R","SIRPA","CSF3R","CD74_CD44","TLR4",
             "CD44","ITGAV_ITGB1","ITGA5_ITGB1","ITGA3_ITGB1","ITGAV_ITGB1","SDC1","SDC4","ITGA5_ITGB1","ITGB1","EGFR","EGFR","EGFR","TGFBR1_TGFBR2","CD74_CD44","CD44"),
  stringsAsFactors = FALSE
)
manual$pair_key <- paste(manual$ligand, manual$receptor, sep = "__")
manual$direction <- factor(manual$direction, levels = directions)
manual <- as.data.table(manual)
# build pair-direction universe: all relevant CellChat pairs in either direction + manual pairs
pairs_dir <- rbindlist(list(
  unique(cc_rel[, .(ligand, receptor, pair_key = paste(ligand, receptor, sep = "__"), direction = "sender_to_macrophage")]),
  unique(cc_rel[, .(ligand, receptor, pair_key = paste(ligand, receptor, sep = "__"), direction = "macrophage_to_epithelial")]),
  manual[, .(ligand, receptor, pair_key, direction = as.character(direction))]
), fill = TRUE)
pairs_dir <- unique(pairs_dir, by = c("pair_key", "direction"))
cat("Candidate pair-direction tests:", nrow(pairs_dir), "\n")

# ---- 2. CellChat support ----
cc_summ_one <- function(d, pair_key, direction, grp) {
  lig <- sub("__.*$", "", pair_key); rec <- sub("^.*__", "", pair_key)
  if (direction == "sender_to_macrophage") {
    z <- d[target == "macrophages" & source != "macrophages" & ligand == lig & receptor == rec]
  } else {
    z <- d[source == "macrophages" & target == "epithelial" & ligand == lig & receptor == rec]
  }
  if (nrow(z) == 0) return(data.table(prob_max = 0, pval_min = NA_real_, n_sig = 0L, sources = "", sig = FALSE))
  zs <- z[pval < 0.05]
  data.table(prob_max = max(z$prob, na.rm = TRUE), pval_min = min(z$pval, na.rm = TRUE),
             n_sig = nrow(zs), sources = paste(unique(z$source), collapse = ";"),
             sig = any(z$pval < 0.05, na.rm = TRUE))
}
# build CC support per subtype x pair x direction
cc_supp <- list()
for (ds in c("SCC", "ADC")) for (grp in c("Treat", "Control")) {
  d <- cc[subtype == ds & group == grp]
  for (i in seq_len(nrow(pairs_dir))) {
    p <- pairs_dir[i]
    s <- cc_summ_one(d, p$pair_key, p$direction, grp)
    s[, `:=`(subtype = ds, group = grp, pair_key = p$pair_key, direction = p$direction, ligand = p$ligand, receptor = p$receptor)]
    cc_supp[[length(cc_supp) + 1]] <- s
  }
}
cc_supp <- rbindlist(cc_supp, fill = TRUE)
ccw <- dcast(cc_supp, subtype + direction + pair_key + ligand + receptor ~ group,
             value.var = c("prob_max", "pval_min", "n_sig", "sources", "sig"), fill = list(prob_max = 0, n_sig = 0L, sig = FALSE))
setnames(ccw, c("prob_max_Treat", "prob_max_Control", "sig_Treat", "sig_Control", "sources_Treat", "sources_Control"),
         c("cc_prob_treat", "cc_prob_control", "cc_sig_treat", "cc_sig_control", "cc_sources_treat", "cc_sources_control"), skip_absent = TRUE)
ccw[, cc_delta := cc_prob_treat - cc_prob_control]
# retain only useful columns
ccw <- ccw[, .(subtype, direction, pair_key, ligand, receptor, cc_prob_treat, cc_prob_control, cc_delta,
               cc_sig_treat, cc_sig_control, cc_sources_treat, cc_sources_control)]
fwrite(ccw, file.path(tab_dir, "table_CellChat_pair_support_v4.csv"))

# ---- 3. NicheNet prior support (sender->macrophage direction only) ----
nn_files <- c(SCC = "nichenet_ligand_activity_SCC_ITGB1_perturb_sig.csv",
              ADC_ARPC1B = "nichenet_ligand_activity_ADC_ARPC1B_perturb_sig.csv",
              ADC_ACTR2 = "nichenet_ligand_activity_ADC_ACTR2_perturb_sig.csv")
nn <- rbindlist(lapply(names(nn_files), function(k) {
  f <- fread(file.path(nic_dir, nn_files[k]))
  f[, analysis := k]
  f[, rank := frank(-activity_pearson, ties.method = "first"), by = analysis]
  f[, .(analysis, ligand, activity_pearson, p_perm, p_adj_perm, rank)]
}))
fwrite(nn, file.path(tab_dir, "table_NicheNet_ligand_prior_v4.csv"))

# ---- 4. donor-level pseudobulk expression and exact permutation ----
perm_test_vec <- function(score, donors) {
  ok <- is.finite(score) & !is.na(donors)
  score <- score[ok]; donors <- donors[ok]
  tr <- unique(donors[grepl("^Treat", donors)]); ct <- unique(donors[grepl("^Control", donors)])
  if (length(tr) < 1 || length(ct) < 1) return(c(nT = NA, nC = NA, meanT = NA, meanC = NA, diff = NA, welch_P = NA, exact_perm_P = NA, n_comb = NA))
  x <- score[donors %in% tr]; y <- score[donors %in% ct]
  obs <- mean(x) - mean(y)
  wt <- tryCatch(t.test(x, y)$p.value, error = function(e) NA_real_)
  allv <- c(x, y); n1 <- length(x)
  if (length(allv) <= 2 || n1 == 0 || n1 == length(allv)) return(c(nT = length(tr), nC = length(ct), meanT = mean(x), meanC = mean(y), diff = obs, welch_P = wt, exact_perm_P = NA, n_comb = NA))
  comb <- combn(length(allv), n1)
  sums1 <- colSums(matrix(allv[as.vector(comb)], nrow = n1))
  stats <- sums1 / n1 - (sum(allv) - sums1) / (length(allv) - n1)
  pperm <- mean(abs(stats) >= abs(obs) - 1e-12)
  c(nT = length(tr), nC = length(ct), meanT = mean(x), meanC = mean(y), diff = obs, welch_P = wt,
    exact_perm_P = pperm, n_comb = ncol(comb))
}

lr_perm <- list(); lr_scores <- list()
for (ds in c("SCC", "ADC")) {
  cat("\n=== Loading full single-cell object", ds, "===\n")
  cn <- ifelse(ds == "SCC", "鳞癌", "腺癌")
  f <- file.path(root, paste0(cn, "单细胞"), "Seurat.Rdata")
  e <- new.env(); nm <- load(f, envir = e); obj <- e[[nm[1]]]
  meta <- obj@meta.data; cells <- colnames(obj)
  cell_donor <- sub("_.*$", "", cells)
  if (all(grepl("^(Treat|Control)\\.GSM", cell_donor))) donor0 <- cell_donor else if ("orig.ident" %in% colnames(meta) && any(grepl("GSM", as.character(meta$orig.ident)))) donor0 <- as.character(meta$orig.ident) else donor0 <- cell_donor
  type0 <- if ("Type" %in% colnames(meta)) as.character(meta$Type) else ifelse(grepl("^Treat", donor0), "Treat", "Control")
  ct0 <- as.character(meta$cellType)
  mal_label <- grep("mal$", unique(ct0), value = TRUE)[1]
  ct0[ct0 %in% c(mal_label, "Normal epi")] <- "epithelial"
  names(ct0) <- cells
  keep_types <- c("macrophages", "epithelial", "fibroblasts", "endothelial cells", "SMC")
  keep_types <- keep_types[keep_types %in% unique(ct0)]
  ok <- ct0 %in% keep_types & type0 %in% c("Treat", "Control") & !is.na(donor0)
  cells <- cells[ok]; donor <- donor0[ok]; ct <- ct0[ok]
  cat("cells kept:", length(cells), "; donors:", paste(names(table(donor)), table(donor), collapse = "; "), "\n")
  # genes needed for candidate pairs
  pd <- pairs_dir[ligand %in% rownames(obj) | TRUE]
  genes_needed <- unique(unlist(strsplit(c(unique(pd$ligand), unique(pd$receptor)), "_")))
  dat <- GetAssayData(obj, assay = "RNA", layer = "data")
  genes_use <- intersect(genes_needed, rownames(dat))
  cat("genes needed:", length(genes_needed), "present:", length(genes_use), "\n")
  dat_sel <- dat[genes_use, cells, drop = FALSE]
  donors <- sort(unique(donor))
  # donor x cell type pseudobulk mean expression
  don_mat <- list()
  for (ctp in keep_types) {
    mm <- matrix(NA_real_, nrow = length(genes_use), ncol = length(donors), dimnames = list(genes_use, donors))
    for (d in donors) {
      idx <- which(donor == d & ct == ctp)
      if (length(idx) > 0) mm[, d] <- Matrix::rowMeans(dat_sel[, idx, drop = FALSE])
    }
    don_mat[[ctp]] <- mm
  }
  # expression fraction (Treat cells) for gating
  tr_cells <- cells[grepl("^Treat", donor)]
  pct_expr <- function(genes, cell_type) {
    idx <- which(ct == cell_type & grepl("^Treat", donor))
    if (length(genes) == 0 || length(idx) == 0) return(NA_real_)
    mean(Matrix::colSums(dat_sel[genes, idx, drop = FALSE] > 0) > 0)
  }
  send_types <- setdiff(keep_types, c("macrophages", "epithelial"))
  for (i in seq_len(nrow(pairs_dir))) {
    p <- pairs_dir[i]
    lig <- intersect(strsplit(p$ligand, "_")[[1]], genes_use)
    rec <- intersect(strsplit(p$receptor, "_")[[1]], genes_use)
    if (length(lig) == 0 || length(rec) == 0) next
    if (p$direction == "sender_to_macrophage") {
      rec_vec <- colMeans(don_mat[["macrophages"]][rec, , drop = FALSE], na.rm = TRUE)
      lig_sum <- rep(0, length(donors)); names(lig_sum) <- donors; n_ok <- 0
      for (s in send_types) {
        lv <- colMeans(don_mat[[s]][lig, , drop = FALSE], na.rm = TRUE); lv[!is.finite(lv)] <- 0
        lig_sum <- lig_sum + lv; n_ok <- n_ok + 1
      }
      if (n_ok > 0) lig_sum <- lig_sum / n_ok
      score <- rec_vec * lig_sum
      pct_lig <- mean(sapply(send_types, function(s) pct_expr(lig, s)), na.rm = TRUE)
      pct_rec <- pct_expr(rec, "macrophages")
      sender_lab <- paste(send_types, collapse = ";")
    } else {
      lig_vec <- colMeans(don_mat[["macrophages"]][lig, , drop = FALSE], na.rm = TRUE)
      rec_vec <- colMeans(don_mat[["epithelial"]][rec, , drop = FALSE], na.rm = TRUE)
      score <- rec_vec * lig_vec
      pct_lig <- pct_expr(lig, "macrophages")
      pct_rec <- pct_expr(rec, "epithelial")
      sender_lab <- "macrophages"
    }
    pt <- perm_test_vec(as.numeric(score), names(score))
    lr_perm[[paste(ds, p$direction, p$pair_key)]] <- data.table(
      subtype = ds, direction = p$direction, pair_key = p$pair_key, ligand = p$ligand, receptor = p$receptor,
      n_donors_treat = as.numeric(pt["nT"]), n_donors_control = as.numeric(pt["nC"]),
      donor_mean_treat = as.numeric(pt["meanT"]), donor_mean_control = as.numeric(pt["meanC"]),
      donor_diff = as.numeric(pt["diff"]), welch_p = as.numeric(pt["welch_P"]),
      exact_perm_p = as.numeric(pt["exact_perm_P"]), n_comb = as.numeric(pt["n_comb"]),
      pct_ligand_sender_treat = pct_lig, pct_receptor_receiver_treat = pct_rec,
      sender_celltypes = sender_lab
    )
    lr_scores[[paste(ds, p$direction, p$pair_key)]] <- data.table(
      subtype = ds, direction = p$direction, pair_key = p$pair_key, ligand = p$ligand, receptor = p$receptor,
      donor = names(score), donor_score = as.numeric(score)
    )
  }
  rm(obj, dat, dat_sel, don_mat); gc()
}
perm <- rbindlist(lr_perm, fill = TRUE)
sc <- rbindlist(lr_scores, fill = TRUE)
perm[, fdr_perm_within_subtype_direction := p.adjust(exact_perm_p, method = "BH"), by = .(subtype, direction)]
fwrite(perm, file.path(tab_dir, "table_LR_donor_permutation_v4.csv"))
fwrite(sc, file.path(tab_dir, "table_LR_donor_scores_v4.csv"))

# ---- 5. merge evidence & consensus classification ----
ev <- merge(perm, ccw, by = c("subtype", "direction", "pair_key", "ligand", "receptor"), all.x = TRUE)
for (v in c("cc_prob_treat", "cc_prob_control", "cc_delta", "cc_sig_treat", "cc_sig_control")) {
  if (!v %in% names(ev)) ev[[v]] <- NA
  ev[[v]] <- as.numeric(ev[[v]])
}
# NicheNet prior: for each subtype use primary target signature
get_nn <- function(ds, lig) {
  an <- if (ds == "SCC") "SCC" else "ADC_ARPC1B"
  z <- nn[analysis == an & ligand == lig]
  if (nrow(z) == 0) return(c(NA_real_, NA_real_, NA_real_))
  c(z$activity_pearson[1], z$p_adj_perm[1], z$rank[1])
}
nn_vals <- t(mapply(function(ds, lig) get_nn(ds, lig), ev$subtype, ev$ligand))
ev[, `:=`(nichenet_activity = nn_vals[, 1], nichenet_fdr = nn_vals[, 2], nichenet_rank = nn_vals[, 3])]
# NicheNet support only sender->macrophage
ev[, nichenet_support := direction == "sender_to_macrophage" & !is.na(nichenet_rank) & nichenet_rank <= 20 & nichenet_fdr < 0.05]
ev[, expr_gate := !is.na(pct_ligand_sender_treat) & !is.na(pct_receptor_receiver_treat) &
     pct_ligand_sender_treat >= 0.10 & pct_receptor_receiver_treat >= 0.10]
ev[, donor_perm_support := !is.na(exact_perm_p) & exact_perm_p < 0.05 & donor_diff > 0]
ev[, cellchat_support := !is.na(cc_sig_treat) & cc_sig_treat == TRUE & cc_prob_treat > 0]
ev[, n_methods := as.integer(cellchat_support) + as.integer(donor_perm_support) + as.integer(nichenet_support)]
ev[, primary_candidate := donor_perm_support & n_methods >= 2 & expr_gate]
ev[, stable_present_both := cellchat_support & !is.na(cc_sig_control) & cc_sig_control == TRUE & expr_gate]
ev[, consensus := fifelse(primary_candidate, "primary_multi_method",
                          fifelse(donor_perm_support & n_methods >= 2 & !expr_gate, "perm_multi_expr_low",
                          fifelse(donor_perm_support & n_methods == 1, "single_method_perm",
                          fifelse(stable_present_both, "stable_present_no_perm_diff", "no_support"))))]
# focus on ECM/integrin-like pairs for main table
ev[, ecm_integrin_focus := grepl("^(COL|LAM|FN1|THBS|SPP1|ANGPTL|TNC|VTN|COMP|FBN1|TGFB|AREG|HBEGF|EREG|FGF2|CSF1|CSF3|BGN)", ligand) |
                              grepl("ITGA|ITGB|ITGAV|CD44|SDC", receptor)]
ev[is.na(ecm_integrin_focus), ecm_integrin_focus := FALSE]
ev <- ev[order(subtype, direction, -n_methods, exact_perm_p), ]
fwrite(ev, file.path(tab_dir, "table_LR_consensus_v4.csv"))
fwrite(ev[primary_candidate == TRUE], file.path(tab_dir, "table_LR_top_consensus_v4.csv"))
fwrite(ev[ecm_integrin_focus == TRUE], file.path(tab_dir, "table_LR_ECM_integrin_focus_v4.csv"))
fwrite(ev[ecm_integrin_focus == TRUE & stable_present_both == TRUE], file.path(tab_dir, "table_LR_stable_ECM_integrin_v4.csv"))

cat("\nPrimary consensus LR pairs (donor perm P<0.05 + >=2 methods + expression gate):\n")
print(ev[primary_candidate == TRUE, .(subtype, direction, pair_key, donor_diff = round(donor_diff, 4),
      exact_perm_p = signif(exact_perm_p, 2), cc_sig_treat, cc_prob_treat = round(cc_prob_treat, 4),
      cc_sig_control, nichenet_rank, nichenet_fdr = signif(nichenet_fdr, 2), n_methods,
      pct_lig = round(pct_ligand_sender_treat, 2), pct_rec = round(pct_receptor_receiver_treat, 2))])
cat("\nECM/integrin stable-present pairs (CellChat sig both groups + expression gate, no donor diff):\n")
print(ev[ecm_integrin_focus == TRUE & stable_present_both == TRUE][order(subtype, direction, exact_perm_p)][1:30,
      .(subtype, direction, pair_key, donor_diff = round(donor_diff, 4), exact_perm_p = signif(exact_perm_p, 2),
        cc_prob_treat = round(cc_prob_treat, 4), cc_prob_control = round(cc_prob_control, 4), nichenet_rank, n_methods)])
cat("\n=== Done:", as.character(Sys.time()), "===\n")
sink()