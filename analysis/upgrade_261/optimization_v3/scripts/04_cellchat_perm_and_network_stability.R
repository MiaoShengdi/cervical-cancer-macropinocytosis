# 04_cellchat_perm_and_network_stability.R
# (A) Donor-label exact permutation test for key CellChat/NicheNet ligand-receptor axes
#     using full single-cell data (all cells, donor-level pseudobulk LR scores).
# (B) Stability summary of the 10 cached PCNet subnetworks used for the WT consensus.
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
})
set.seed(20261224)
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
cc_dir <- file.path(up, "03_upstream_regulation", "cellchat")
vp_dir <- file.path(up, "02_virtual_perturbation")
out_dir <- file.path(up, "optimization_v3", "04_cellchat_perm_network")
tab_dir <- file.path(out_dir, "tables"); dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
log_dir <- file.path(up, "optimization_v3", "logs"); dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(log_dir, "04_cellchat_perm_network.log"), split = TRUE)
cat("=== CellChat donor permutation + network stability start:", as.character(Sys.time()), "===\n")

# ---------------- A. Donor-level LR permutation ----------------
manual_pairs <- list(
  SCC = data.frame(ligand = c("CSF1", "CSF3", "CSF3", "TGFB1", "BGN", "CSF1", "ANGPTL4"),
                   receptor = c("CSF1R", "CSF3R", "CSF2RA", "TGFBR1_TGFBR2", "TLR4", "SIRPA", "ITGA5_ITGB1"),
                   stringsAsFactors = FALSE),
  ADC = data.frame(ligand = c("ANGPTL4", "ANGPTL4", "ANGPTL4", "ANGPTL4", "AREG", "FGF2", "TGFB3"),
                   receptor = c("ITGA5_ITGB1", "SDC3", "SDC4", "ITGB1", "EGFR", "FGFR1", "TGFBR1_TGFBR2"),
                   stringsAsFactors = FALSE)
)
get_key_pairs <- function(ds) {
  tfile <- file.path(cc_dir, paste0("cellchat_", ds, "_Treat_to_macrophage_LR.csv"))
  cfile <- file.path(cc_dir, paste0("cellchat_", ds, "_Control_to_macrophage_LR.csv"))
  tt <- fread(tfile, data.table = FALSE); cc <- fread(cfile, data.table = FALSE)
  tt <- tt[order(-tt$prob), ]; cc <- cc[order(-cc$prob), ]
  tt <- head(tt, 15); cc <- head(cc, 15)
  top <- rbind(tt[, c("ligand", "receptor", "source", "prob", "pathway_name")],
               cc[, c("ligand", "receptor", "source", "prob", "pathway_name")])
  top$pair_id <- paste(top$ligand, top$receptor, sep = "__")
  top <- top[!duplicated(top$pair_id), c("pair_id", "ligand", "receptor", "pathway_name")]
  top$in_cellchat_top <- TRUE
  man <- manual_pairs[[ds]]; man$pair_id <- paste(man$ligand, man$receptor, sep = "__")
  man$pathway_name <- "manual_NicheNet_key"; man$in_cellchat_top <- FALSE
  out <- merge(top, man, by = c("pair_id", "ligand", "receptor"), all = TRUE, suffixes = c("", "_manual"))
  out$in_cellchat_top[is.na(out$in_cellchat_top)] <- FALSE
  out$pathway_name[is.na(out$pathway_name)] <- out$pathway_name_manual[is.na(out$pathway_name)]
  out$manual_key <- out$pair_id %in% man$pair_id
  out[, c("pair_id", "ligand", "receptor", "pathway_name", "in_cellchat_top", "manual_key")]
}

perm_test_vec <- function(score, donors) {
  tr <- donors[grepl("^Treat", donors)]; ct <- donors[grepl("^Control", donors)]
  if (length(tr) == 0 || length(ct) == 0) {
    dt <- tapply(score, donors, mean)
    tr <- names(dt)[grepl("^Treat", names(dt))]; ct <- names(dt)[grepl("^Control", names(dt))]
  }
  x <- score[donors %in% tr]; y <- score[donors %in% ct]
  obs <- mean(x) - mean(y)
  wt <- tryCatch(t.test(x, y)$p.value, error = function(e) NA_real_)
  allv <- c(x, y); n1 <- length(x)
  comb <- combn(length(allv), n1)
  # column-wise means difference via matrix algebra
  sums1 <- colSums(matrix(allv[as.vector(comb)], nrow = n1))
  stats <- sums1 / n1 - (sum(allv) - sums1) / (length(allv) - n1)
  pperm <- mean(abs(stats) >= abs(obs) - 1e-12)
  c(nT = length(x), nC = length(y), meanT = mean(x), meanC = mean(y), diff = obs,
    welch_P = wt, exact_perm_P = pperm, n_comb = ncol(comb))
}

lr_tables <- list(); score_tables <- list()
for (ds in c("SCC", "ADC")) {
  cat("\n=== Loading full single-cell object for", ds, "===\n")
  cn <- ifelse(ds == "SCC", "鳞癌", "腺癌")
  f <- file.path(root, paste0(cn, "单细胞"), "Seurat.Rdata")
  e <- new.env(); nm <- load(f, envir = e); obj <- e[[nm[1]]]
  meta <- obj@meta.data
  cells <- colnames(obj)
  cell_donor <- sub("_.*$", "", cells)
  if (all(grepl("^(Treat|Control)\\.GSM", cell_donor))) {
    donor <- cell_donor
  } else if ("orig.ident" %in% colnames(meta) && any(grepl("GSM", as.character(meta$orig.ident)))) {
    donor <- as.character(meta$orig.ident)
  } else {
    donor <- sub("_.*$", "", cells)
  }
  type <- if ("Type" %in% colnames(meta)) as.character(meta$Type) else ifelse(grepl("^Treat", donor), "Treat", "Control")
  ct <- as.character(meta$cellType)
  mal_label <- grep("mal$", unique(ct), value = TRUE)[1]
  ct[ct %in% c(mal_label, "Normal epi")] <- "epithelial"
  names(ct) <- cells
  keep_types <- c("macrophages", "epithelial", "fibroblasts", "endothelial cells", "SMC")
  keep_types <- keep_types[keep_types %in% unique(ct)]
  ok <- ct %in% keep_types & type %in% c("Treat", "Control") & !is.na(donor)
  cells <- cells[ok]; donor <- donor[ok]; ct <- ct[ok]; type <- type[ok]
  cat("Cells kept:", length(cells), "; donors:", paste(names(table(donor)), table(donor), collapse = "; "), "\n")
  pairs <- get_key_pairs(ds)
  needed <- unique(unlist(strsplit(c(unique(pairs$ligand), unique(pairs$receptor)), "_")))
  dat <- GetAssayData(obj, assay = "RNA", layer = "data")
  genes_use <- intersect(needed, rownames(dat))
  cat("Pairs:", nrow(pairs), "; genes needed:", length(needed), "present:", length(genes_use), "\n")
  dat_sel <- dat[genes_use, cells, drop = FALSE]
  donors <- sort(unique(donor))
  # pseudobulk mean expression per donor x cell type
  don_mat <- list()
  for (ctp in keep_types) {
    mm <- matrix(NA_real_, nrow = length(genes_use), ncol = length(donors),
                 dimnames = list(genes_use, donors))
    for (d in donors) {
      idx <- which(donor == d & ct == ctp)
      if (length(idx) >= 5) mm[, d] <- Matrix::rowMeans(dat_sel[, idx, drop = FALSE])
      else if (length(idx) > 0) mm[, d] <- Matrix::rowMeans(dat_sel[, idx, drop = FALSE])
    }
    don_mat[[ctp]] <- mm
    cat("  donor-celltype", ctp, ": non-NA donors", sum(colSums(!is.na(mm)) > 0), "\n")
  }
  senders <- setdiff(keep_types, "macrophages")
  pair_scores <- list()
  for (i in seq_len(nrow(pairs))) {
    lig <- intersect(strsplit(pairs$ligand[i], "_")[[1]], genes_use)
    rec <- intersect(strsplit(pairs$receptor[i], "_")[[1]], genes_use)
    if (length(lig) == 0 || length(rec) == 0) next
    rec_vec <- colMeans(don_mat[["macrophages"]][rec, , drop = FALSE], na.rm = TRUE)
    lig_sum <- rep(0, length(donors)); names(lig_sum) <- donors; n_ok <- 0
    for (s in senders) {
      lv <- colMeans(don_mat[[s]][lig, , drop = FALSE], na.rm = TRUE)
      lv[!is.finite(lv)] <- 0
      lig_sum <- lig_sum + lv; n_ok <- n_ok + 1
    }
    score <- rec_vec * lig_sum
    pair_scores[[pairs$pair_id[i]]] <- score
    pt <- perm_test_vec(score, donors)
    lr_tables[[paste(ds, pairs$pair_id[i])]] <- data.frame(
      subtype = ds, pair_id = pairs$pair_id[i], ligand = pairs$ligand[i], receptor = pairs$receptor[i],
      pathway_name = pairs$pathway_name[i], in_cellchat_top = pairs$in_cellchat_top[i],
      manual_key = pairs$manual_key[i],
      n_donors_Treat = pt["nT"], n_donors_Control = pt["nC"],
      donor_mean_Treat = pt["meanT"], donor_mean_Control = pt["meanC"],
      donor_diff = pt["diff"], welch_P = pt["welch_P"], exact_perm_P = pt["exact_perm_P"],
      n_comb = pt["n_comb"], stringsAsFactors = FALSE
    )
  }
  # total communication score over all tested pairs
  if (length(pair_scores) > 0) {
    mat_sc <- do.call(rbind, pair_scores)  # pairs x donors
    total_sc <- colSums(mat_sc, na.rm = TRUE)
    pt <- perm_test_vec(total_sc, donors)
    lr_tables[[paste(ds, "TOTAL_top_LR")]] <- data.frame(
      subtype = ds, pair_id = "TOTAL_top_LR", ligand = "ALL_TESTED_PAIRS", receptor = "macrophages",
      pathway_name = "aggregate", in_cellchat_top = NA, manual_key = NA,
      n_donors_Treat = pt["nT"], n_donors_Control = pt["nC"],
      donor_mean_Treat = pt["meanT"], donor_mean_Control = pt["meanC"],
      donor_diff = pt["diff"], welch_P = pt["welch_P"], exact_perm_P = pt["exact_perm_P"],
      n_comb = pt["n_comb"], stringsAsFactors = FALSE
    )
    mat_sc_df <- as.data.frame(t(mat_sc)); mat_sc_df$donor <- rownames(mat_sc_df)
    score_tables[[ds]] <- mat_sc_df
  }
  rm(obj, dat, dat_sel, don_mat); gc()
}
lr_res <- do.call(rbind, lr_tables); rownames(lr_res) <- NULL
lr_res$FDR_perm_within_subtype <- NA_real_
for (ds in unique(lr_res$subtype)) {
  idx <- lr_res$subtype == ds & lr_res$pair_id != "TOTAL_top_LR"
  lr_res$FDR_perm_within_subtype[idx] <- p.adjust(lr_res$exact_perm_P[idx], "BH")
}
lr_res <- lr_res[order(lr_res$subtype, lr_res$exact_perm_P), ]
fwrite(lr_res, file.path(tab_dir, "cellchat_donor_permutation_LR.csv"))
cat("\nDonor-level LR permutation results:\n")
print(lr_res[, c("subtype", "pair_id", "n_donors_Treat", "n_donors_Control", "donor_diff", "welch_P", "exact_perm_P", "FDR_perm_within_subtype")])

# ---------------- B. 10-subnetwork stability ----------------
pad_net <- function(m, genes) {
  if (inherits(m, "dgCMatrix")) m <- as(m, "CsparseMatrix")
  rn <- rownames(m); cn <- colnames(m)
  ii <- match(rn, genes); jj <- match(cn, genes)
  p <- m@p
  j_idx <- rep.int(jj, diff(p))
  i_idx <- ii[m@i + 1L]
  sparseMatrix(i = i_idx, j = j_idx, x = m@x, dims = c(length(genes), length(genes)),
               dimnames = list(genes, genes))
}
stab_rows <- list(); pair_rows <- list()
for (ds in c("SCC", "ADC")) {
  genes <- readLines(file.path(vp_dir, "inputs", paste0(ds, "_selected_genes.txt")))
  n_genes <- length(genes); TOPK <- 50000L
  edges <- list()
  for (i in 1:10) {
    f <- file.path(vp_dir, "wt_cache", paste0(ds, "_main5000_net_", i, ".rds"))
    m <- pad_net(readRDS(f), genes)
    s <- summary(m)
    ord <- order(-abs(s$x))[seq_len(min(TOPK, nrow(s)))]
    s <- s[ord, ]
    edges[[i]] <- data.frame(key = (s$i - 1) * n_genes + s$j, weight = s$x)
  }
  jac <- c(); rho <- c()
  for (i in 1:9) for (j in (i + 1):10) {
    e1 <- edges[[i]]; e2 <- edges[[j]]
    common <- intersect(e1$key, e2$key)
    jj <- length(common) / (nrow(e1) + nrow(e2) - length(common))
    rr <- if (length(common) > 100) suppressWarnings(cor(e1$weight[match(common, e1$key)],
                                                          e2$weight[match(common, e2$key)], method = "spearman")) else NA_real_
    jac <- c(jac, jj); rho <- c(rho, rr)
    pair_rows[[paste(ds, i, j)]] <- data.frame(subtype = ds, net_i = i, net_j = j,
      jaccard_top50k = jj, spearman_common_top50k = rr, n_common_top50k = length(common))
  }
  stab_rows[[ds]] <- data.frame(
    subtype = ds, n_subnetworks = 10, n_genes = n_genes, top_k = TOPK,
    median_jaccard_top50k = median(jac, na.rm = TRUE), min_jaccard_top50k = min(jac, na.rm = TRUE),
    max_jaccard_top50k = max(jac, na.rm = TRUE),
    median_spearman_common = median(rho, na.rm = TRUE),
    min_spearman_common = min(rho, na.rm = TRUE), max_spearman_common = max(rho, na.rm = TRUE),
    n_pairs = length(jac)
  )
  cat("\nNetwork stability", ds, ":\n"); print(stab_rows[[ds]])
}
stab <- do.call(rbind, stab_rows); fwrite(stab, file.path(tab_dir, "network_subnetwork_stability_summary.csv"))
pairs_df <- do.call(rbind, pair_rows); fwrite(pairs_df, file.path(tab_dir, "network_subnetwork_pairwise_stability.csv"))
cat("\n=== Done:", as.character(Sys.time()), "===\n")
sink()