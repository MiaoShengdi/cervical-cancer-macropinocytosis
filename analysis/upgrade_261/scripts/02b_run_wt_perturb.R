# 02b_run_wt_perturb.R
# Build one consensus WT network per subtype (10 x 500-cell PCNet subnetworks, tensor CP K=3),
# then run virtual KO (outgoing row = 0) and OE (outgoing row x 10) from the same WT.
# Usage: Rscript 02b_run_wt_perturb.R <subtype> <targets_csv> <tag>
suppressPackageStartupMessages({
  library(scTenifoldNet)
  library(scTenifoldKnk)
  library(Matrix)
  library(data.table)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 02b_run_wt_perturb.R <SCC|ADC> <gene1,gene2> <tag>")
subtype <- args[1]
targets <- strsplit(args[2], ",")[[1]]
tag <- args[3]
n_workers <- if (length(args) >= 4) as.integer(args[4]) else min(10L, max(1L, detectCores() - 2L))

root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
in_dir <- file.path(up, "02_virtual_perturbation", "inputs")
res_dir <- file.path(up, "02_virtual_perturbation", "results")
cache_dir <- file.path(up, "02_virtual_perturbation", "wt_cache"); dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
log_dir <- file.path(up, "logs")
log_file <- file.path(log_dir, paste0("02b_", subtype, "_", tag, ".log"))
sink(log_file, split = TRUE)
cat("=== Virtual perturbation:", subtype, tag, " targets:", paste(targets, collapse=","),
    " workers:", n_workers, " start:", as.character(Sys.time()), "===\n")

input_file <- if (grepl("sens3000", tag, fixed = TRUE)) paste0(subtype, "_counts_selected_sens3000.rds") else paste0(subtype, "_counts_selected.rds")
mat <- readRDS(file.path(in_dir, input_file))
genes <- rownames(mat)
n_genes <- nrow(mat); n_cells <- ncol(mat)
cat("Input matrix:", n_genes, "genes x", n_cells, "cells\n")
if (!all(targets %in% genes)) stop("Missing target genes: ", paste(setdiff(targets, genes), collapse=","))

# Precompute cell sampling exactly in reference order (set.seed(12345); 10 x sample(500, replace=TRUE))
set.seed(12345)
cell_idx <- lapply(seq_len(10), function(i) sample(seq_len(n_cells), 500, replace = TRUE))

# Worker function: one PCNet on one 500-cell subsample, nCores=1 inside pcNet
run_pc <- function(i) {
  suppressPackageStartupMessages(library(scTenifoldNet))
  t0 <- Sys.time()
  Z <- as.matrix(mat[, cell_idx[[i]]])
  Z <- Z[rowSums(Z) > 0, , drop = FALSE]
  net <- scTenifoldNet:::pcNet(Z, nComp = 3, scaleScores = TRUE, symmetric = FALSE,
                               q = 0.9, verbose = FALSE, nCores = 1)
  list(net = net, elapsed = as.numeric(difftime(Sys.time(), t0, units = "secs")), n_genes_nonzero = nrow(Z))
}

pad_net <- function(m, genes) {
  # map sparse submatrix into full gene x gene coordinates (zeros remain implicit)
  if (inherits(m, "dgCMatrix")) m <- as(m, "CsparseMatrix")
  rn <- rownames(m); cn <- colnames(m)
  ii <- match(rn, genes); jj <- match(cn, genes)
  if (anyNA(ii) || anyNA(jj)) stop("Network genes not in selected gene list")
  p <- m@p
  j_idx <- rep.int(jj, diff(p))
  i_idx <- ii[m@i + 1L]
  sparseMatrix(i = i_idx, j = j_idx, x = m@x, dims = c(length(genes), length(genes)),
               dimnames = list(genes, genes))
}

net_files <- file.path(cache_dir, paste0(subtype, "_", tag, "_net_", 1:10, ".rds"))
todo <- which(!file.exists(net_files))
cat("Cached subnetworks:", 10 - length(todo), " / 10; to build:", length(todo), "\n")
times <- data.frame(net = 1:10, elapsed_sec = NA_real_, n_genes_nonzero = NA_integer_)
if (length(todo) > 0) {
  cl <- makePSOCKcluster(n_workers)
  on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)
  clusterExport(cl, c("mat", "cell_idx", "run_pc"), envir = environment())
  clusterEvalQ(cl, suppressPackageStartupMessages(library(scTenifoldNet)))
  res_list <- parLapply(cl, todo, function(i) run_pc(i))
  stopCluster(cl); cl <- NULL
  for (k in seq_along(todo)) {
    i <- todo[k]; z <- res_list[[k]]; net <- z$net
    times$elapsed_sec[i] <- z$elapsed
    times$n_genes_nonzero[i] <- z$n_genes_nonzero
    saveRDS(net, net_files[i])
    cat(sprintf("  subnetwork %d built in %.1f s (nonzero genes: %d)\n", i, z$elapsed, nrow(net)))
  }
  rm(res_list); gc()
} else {
  cat("All subnetworks already cached; skipping PCNet build.\n")
}
fwrite(times, file.path(res_dir, paste0(subtype, "_", tag, "_subnetwork_times.csv")))

cat("Loading and padding 10 subnetworks...\n")
t0 <- Sys.time()
net_list <- lapply(net_files, function(f) pad_net(readRDS(f), genes))
cat("Pad done:", round(as.numeric(difftime(Sys.time(), t0, units="secs")), 1), "s; total nnz:",
    sum(vapply(net_list, function(m) length(m@x), numeric(1))), "\n")
gc()

# Tensor CP decomposition (K=3), identical parameters to reference
cat("Running tensor decomposition (5334 x 5334 x 10, K=3)...\n")
t0 <- Sys.time()
td <- scTenifoldNet::tensorDecomposition(xList = net_list, K = 3, maxError = 1e-5,
                                         maxIter = 1000, nDecimal = 3, seed = 1)
cat("Tensor decomposition elapsed:", round(as.numeric(difftime(Sys.time(), t0, units="secs")), 1), "s\n")
rm(net_list); gc()
WT_raw <- td$X
WT <- scTenifoldKnk:::strictDirection(WT_raw, lambda = 0)
WT <- as.matrix(WT)
diag(WT) <- 0
WT <- t(WT)
cat("WT matrix:", nrow(WT), "x", ncol(WT), "; nnz:", sum(WT != 0),
    "; range:", paste(range(WT), collapse = " to "), "\n")
for (g in targets) cat("  target", g, "row nnz:", sum(WT[g, ] != 0), "col nnz:", sum(WT[, g] != 0), "\n")
if (any(vapply(targets, function(g) sum(WT[g, ] != 0) == 0, logical(1)))) {
  stop("At least one target has an all-zero outgoing row after WT construction; check gene mapping/orientation")
}
rm(WT_raw, td); gc()

wt_sparse <- Matrix(WT, sparse = TRUE)
saveRDS(wt_sparse, file.path(res_dir, paste0(subtype, "_", tag, "_WT_sparse.rds")))
saveRDS(list(genes = genes, dim = dim(WT), n_edges = sum(WT != 0),
             q = 0.9, nNet = 10, nCells = 500, nComp = 3, K = 3,
             maxIter = 1000, maxError = 1e-5, nDecimal = 3,
             lambda = 0, oe_factor = 10, seed = 12345,
             cell_idx = cell_idx),
        file.path(res_dir, paste0(subtype, "_", tag, "_WT_meta.rds")))

# Perturbations from same WT
run_one <- function(gene, mode) {
  cat("\n--- Perturbation:", subtype, gene, mode, "---\n")
  t0 <- Sys.time()
  P <- WT
  if (mode == "KO") {
    P[gene, ] <- 0
  } else if (mode == "OE") {
    P[gene, ] <- P[gene, ] * 10
  } else stop("mode must be KO or OE")
  cat("Perturbed matrix ready:", round(as.numeric(difftime(Sys.time(), t0, units="secs")), 1), "s; nonzero edges changed target row\n")
  t1 <- Sys.time()
  MA <- scTenifoldNet::manifoldAlignment(WT, P, d = 2, nCores = 8)
  cat("Manifold alignment elapsed:", round(as.numeric(difftime(Sys.time(), t1, units="secs")), 1), "s\n")
  t2 <- Sys.time()
  DR <- scTenifoldKnk:::dRegulation(MA, gKO = gene)
  cat("dRegulation elapsed:", round(as.numeric(difftime(Sys.time(), t2, units="secs")), 1), "s\n")
  DR$gene <- as.character(DR$gene)
  full_file <- file.path(res_dir, paste0(subtype, "_", tag, "_", gene, "_", mode, "_full.csv"))
  sig_file <- file.path(res_dir, paste0(subtype, "_", tag, "_", gene, "_", mode, "_sig.csv"))
  fwrite(DR, full_file)
  DR_sig <- DR[DR$gene != gene & DR$p.adj < 0.05, , drop = FALSE]
  fwrite(DR_sig, sig_file)
  # also save alignment coordinates (small)
  fwrite(data.frame(name = rownames(MA), NLMA1 = MA[,1], NLMA2 = MA[,2]),
         file.path(res_dir, paste0(subtype, "_", tag, "_", gene, "_", mode, "_alignment.csv")))
  summ <- data.frame(subtype = subtype, tag = tag, gene = gene, mode = mode,
                     n_genes_tested = nrow(DR), n_sig_padj05_excluding_target = nrow(DR_sig),
                     n_sig_padj05_including_target = sum(DR$p.adj < 0.05),
                     target_distance = DR$distance[DR$gene == gene][1],
                     target_Z = DR$Z[DR$gene == gene][1],
                     target_p.adj = DR$p.adj[DR$gene == gene][1],
                     top_sig_gene = if (nrow(DR_sig) > 0) DR_sig$gene[1] else NA,
                     top_sig_Z = if (nrow(DR_sig) > 0) DR_sig$Z[1] else NA,
                     elapsed_sec = as.numeric(difftime(Sys.time(), t0, units = "secs")),
                     stringsAsFactors = FALSE)
  fwrite(summ, file.path(res_dir, paste0(subtype, "_", tag, "_", gene, "_", mode, "_summary.csv")))
  cat("Significant (p.adj<0.05, excl target):", nrow(DR_sig), "; top:",
      paste(head(DR_sig$gene, 10), collapse = ", "), "\n")
  rm(P, MA, DR, DR_sig); gc()
  summ
}

summ_list <- list()
for (g in targets) {
  summ_list[[paste(g, "KO")]] <- run_one(g, "KO")
  summ_list[[paste(g, "OE")]] <- run_one(g, "OE")
}
summ_all <- do.call(rbind, summ_list)
fwrite(summ_all, file.path(res_dir, paste0(subtype, "_", tag, "_perturbation_summary.csv")))
cat("\nPerturbation summary:\n"); print(summ_all)
cat("\n=== Done:", subtype, tag, as.character(Sys.time()), "===\n")
sink()