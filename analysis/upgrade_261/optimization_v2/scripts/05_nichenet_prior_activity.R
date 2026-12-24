# Lightweight NicheNet-style prior-based ligand activity analysis (no nichenetr package dependency)
# Uses NicheNet human LR network + ligand-target regulatory-potential matrix,
# and CellChat signaling expression by cell type.
suppressPackageStartupMessages({
  library(Matrix)
})

base <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v2/05_nichenet"
prior_dir <- file.path(base, "prior")
input_dir <- file.path(base, "inputs")
res_dir <- file.path(base, "results")
tab_dir <- file.path(base, "tables")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

cat("Reading NicheNet priors...\n")
lr <- readRDS(file.path(prior_dir, "lr_network_human_21122021.rds"))
lt <- readRDS(file.path(prior_dir, "ligand_target_matrix_nsga2r_final.rds"))
cat("LR network:", nrow(lr), "pairs; ligand-target matrix class:", class(lt), "dim:", paste(dim(lt), collapse = "x"), "\n")
# Orientation of this prior file: rows = target genes (33,354), columns = ligands (1,226)
lt_targets <- rownames(lt)
lt_ligands <- colnames(lt)
cat("Ligand columns in LR network from:", sum(lt_ligands %in% lr$from), "/", length(lt_ligands), "\n")
if (!is.matrix(lt)) {
  if (!inherits(lt, "Matrix")) lt <- as.matrix(lt)
}
if (is.null(rownames(lt)) || is.null(colnames(lt))) stop("ligand_target_matrix must have rownames/colnames")
lr$from <- as.character(lr$from)
lr$to <- as.character(lr$to)

cellchat_dir <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/03_upstream_regulation/cellchat"
module_dir <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/04_downstream_chain/results"

specs <- data.frame(
  analysis = c("SCC_ITGB1_module_pos", "SCC_ITGB1_perturb_sig", "ADC_ARPC1B_perturb_sig", "ADC_ACTR2_perturb_sig"),
  dataset = c("SCC", "SCC", "ADC", "ADC"),
  target_dir = c(module_dir, input_dir, input_dir, input_dir),
  module_file = c("modules_SCC_ITGB1.csv", "SCC_ITGB1_perturb_sig.csv", "ADC_ARPC1B_perturb_sig.csv", "ADC_ACTR2_perturb_sig.csv"),
  module = c("module_pos", "perturb_sig", "perturb_sig", "perturb_sig"),
  stringsAsFactors = FALSE
)

# thresholds
expr_mean_cut <- 0.1
expr_pct_cut <- 0.05
sender_pct_cut <- 0.10
bg_mean_cut <- 0.05
bg_pct_cut <- 0.05
n_perm <- 1000
perm_seed <- 261
set.seed(perm_seed)

summary_rows <- list()
for (si in seq_len(nrow(specs))) {
  sp <- specs[si, ]
  cat("\n=== ", sp$analysis, " ===\n", sep = "")
  ex <- readRDS(file.path(input_dir, paste0(sp$dataset, "_Treat_celltype_expr.rds")))
  mean_expr <- ex$mean_expr
  pct_expr <- ex$pct_expr
  mat_genes <- rownames(mean_expr)
  cts <- colnames(mean_expr)
  cat("Cell types:", paste(cts, collapse = ", "), "; cell counts:",
      paste(paste0(cts, "=", ex$n_cells[cts]), collapse = ", "), "\n")
  mac <- "macrophages"
  if (!(mac %in% cts)) stop("macrophages not in cell types")

  mod_df <- read.csv(file.path(sp$target_dir, sp$module_file), stringsAsFactors = FALSE)
  mod_genes <- unique(mod_df$gene[mod_df$module == sp$module])
  mod_genes <- intersect(mod_genes, mat_genes)
  # target genes must be expressed in macrophages and present in ligand-target matrix
  mac_mean <- mean_expr[, mac]; mac_pct <- pct_expr[, mac]
  bg_genes <- mat_genes[mac_mean > bg_mean_cut & mac_pct > bg_pct_cut]
  bg_genes <- intersect(bg_genes, lt_targets)
  target_genes <- intersect(mod_genes, bg_genes)
  cat("Module genes:", length(mod_genes), "in matrix; expressed macrophage background:", length(bg_genes),
      "; target genes in background:", length(target_genes), "\n")

  # candidate ligands and valid receptors
  lr_sub <- lr[lr$from %in% lt_ligands, , drop = FALSE]
  # receptor expressed in macrophages
  lr_sub$receptor_mac_mean <- ifelse(lr_sub$to %in% mat_genes, mean_expr[match(lr_sub$to, mat_genes), mac], NA_real_)
  lr_sub$receptor_mac_pct <- ifelse(lr_sub$to %in% mat_genes, pct_expr[match(lr_sub$to, mat_genes), mac], NA_real_)
  lr_valid <- lr_sub[!is.na(lr_sub$receptor_mac_mean) & lr_sub$receptor_mac_mean > expr_mean_cut & lr_sub$receptor_mac_pct > expr_pct_cut, , drop = FALSE]

  # ligand expression in any sender (all non-macrophage cell types plus macrophages? exclude receiver macrophages for sender)
  sender_cts <- setdiff(cts, mac)
  lig_sender_mean <- sapply(sender_cts, function(ct) ifelse(lr_valid$from %in% mat_genes, mean_expr[match(lr_valid$from, mat_genes), ct], NA_real_))
  lig_sender_pct <- sapply(sender_cts, function(ct) ifelse(lr_valid$from %in% mat_genes, pct_expr[match(lr_valid$from, mat_genes), ct], NA_real_))
  if (is.null(dim(lig_sender_mean))) { lig_sender_mean <- matrix(lig_sender_mean, ncol = 1, dimnames = list(NULL, sender_cts)) }
  if (is.null(dim(lig_sender_pct))) { lig_sender_pct <- matrix(lig_sender_pct, ncol = 1, dimnames = list(NULL, sender_cts)) }
  # fix column names
  colnames(lig_sender_mean) <- sender_cts; colnames(lig_sender_pct) <- sender_cts
  expressed_sender <- lig_sender_mean > expr_mean_cut & lig_sender_pct > sender_pct_cut
  lr_valid$sender_cells <- apply(expressed_sender, 1, function(z) paste(sender_cts[z], collapse = ";"))
  lr_valid$max_sender_mean <- apply(lig_sender_mean, 1, function(z) ifelse(all(is.na(z)), NA_real_, max(z, na.rm = TRUE)))
  lr_valid <- lr_valid[nzchar(lr_valid$sender_cells), , drop = FALSE]
  # collapse duplicate ligand-receptor pairs (databases)
  lr_out <- aggregate(cbind(database) ~ from + to + receptor_mac_mean + receptor_mac_pct + sender_cells + max_sender_mean,
                      data = transform(lr_valid, database = as.character(database)), FUN = function(z) paste(unique(z), collapse = ";"))
  names(lr_out)[1:2] <- c("ligand", "receptor")
  lr_out$analysis <- sp$analysis
  write.csv(lr_out, file.path(res_dir, paste0("nichenet_lr_pairs_", sp$analysis, ".csv")), row.names = FALSE)
  lig_candidates <- sort(unique(lr_out$ligand))
  cat("Valid ligand-receptor pairs:", nrow(lr_out), "unique ligands:", length(lig_candidates), "\n")

  if (length(target_genes) < 5 || length(lig_candidates) < 1) {
    warning("Too few targets/ligands for ", sp$analysis)
    next
  }
  # ligand activity: Pearson correlation between prior ligand-target regulatory potential and target-set membership across macrophage background genes
  Y <- t(lt[bg_genes, lig_candidates, drop = FALSE])
  Y <- as.matrix(Y)
  Y <- Y[, bg_genes, drop = FALSE]
  # row-standardize
  Y_mean <- rowMeans(Y, na.rm = TRUE)
  Y_sd <- apply(Y, 1, sd, na.rm = TRUE)
  Y_z <- (Y - Y_mean) / ifelse(Y_sd == 0, NA_real_, Y_sd)
  Y_z[!is.finite(Y_z)] <- 0
  g <- as.numeric(bg_genes %in% target_genes)
  g_z <- (g - mean(g)) / sd(g)
  obs <- as.numeric(Y_z %*% g_z / (length(g) - 1))
  # permutation null: same target size random gene sets from background
  n_target <- sum(g)
  perm_counts <- integer(length(lig_candidates))
  batch <- 250
  n_done <- 0
  while (n_done < n_perm) {
    bs <- min(batch, n_perm - n_done)
    G <- matrix(0, nrow = length(bg_genes), ncol = bs)
    for (b in seq_len(bs)) G[sample.int(length(bg_genes), n_target), b] <- 1
    Gz <- scale(G, center = TRUE, scale = TRUE)
    perm_scores <- Y_z %*% Gz / (length(g) - 1)
    perm_counts <- perm_counts + rowSums(perm_scores >= obs)
    n_done <- n_done + bs
  }
  p_perm <- (1 + perm_counts) / (n_perm + 1)
  act <- data.frame(
    analysis = sp$analysis, ligand = lig_candidates,
    activity_pearson = obs,
    p_perm = p_perm,
    p_adj_perm = p.adjust(p_perm, "BH"),
    n_targets = n_target,
    n_background = length(bg_genes),
    n_perm = n_perm,
    stringsAsFactors = FALSE
  )
  act <- act[order(-act$activity_pearson), ]
  write.csv(act, file.path(res_dir, paste0("nichenet_ligand_activity_", sp$analysis, ".csv")), row.names = FALSE)

  # ligand-target links for top 20 ligands x module target genes
  top_lig <- head(act$ligand, 20)
  links <- list()
  for (lg in top_lig) {
    vals <- as.numeric(lt[target_genes, lg])
    links[[lg]] <- data.frame(analysis = sp$analysis, ligand = lg, target = target_genes,
                              regulatory_potential = vals, stringsAsFactors = FALSE)
  }
  links <- do.call(rbind, links)
  links <- links[order(links$ligand, -links$regulatory_potential), ]
  write.csv(links, file.path(res_dir, paste0("nichenet_ligand_target_links_", sp$analysis, ".csv")), row.names = FALSE)

  # add best LR pair and sender info for top ligands
  top_lr <- lr_out[lr_out$ligand %in% top_lig, , drop = FALSE]
  top_lr <- merge(top_lr, act[, c("ligand", "activity_pearson", "p_perm", "p_adj_perm")], by = "ligand", all.x = TRUE)
  top_lr <- top_lr[order(-top_lr$activity_pearson, -top_lr$max_sender_mean), ]
  write.csv(top_lr, file.path(res_dir, paste0("nichenet_top_ligand_lr_pairs_", sp$analysis, ".csv")), row.names = FALSE)

  cat("Top 10 ligands by prior activity:\n")
  print(head(act[, c("ligand", "activity_pearson", "p_perm", "p_adj_perm")], 10), row.names = FALSE)
  cat("Top 5 LR pairs among top ligands:\n")
  print(head(top_lr[, c("ligand", "receptor", "sender_cells", "receptor_mac_mean", "activity_pearson")], 5), row.names = FALSE)

  summary_rows[[si]] <- data.frame(
    analysis = sp$analysis, dataset = sp$dataset, module = sp$module,
    n_module_genes_in_matrix = length(mod_genes),
    n_target_genes_in_background = length(target_genes),
    n_background_genes = length(bg_genes),
    n_valid_lr_pairs = nrow(lr_out), n_candidate_ligands = length(lig_candidates),
    top_ligand = act$ligand[1], top_activity = act$activity_pearson[1], top_p_perm = act$p_perm[1],
    top_lr_pair = ifelse(nrow(top_lr) > 0, paste(top_lr$ligand[1], "->", top_lr$receptor[1], sep = " "), NA_character_),
    top_sender = ifelse(nrow(top_lr) > 0, top_lr$sender_cells[1], NA_character_),
    stringsAsFactors = FALSE
  )
}
summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, file.path(tab_dir, "nichenet_prior_activity_summary.csv"), row.names = FALSE)
cat("\nSaved NicheNet lightweight prior results to", base, "\n")