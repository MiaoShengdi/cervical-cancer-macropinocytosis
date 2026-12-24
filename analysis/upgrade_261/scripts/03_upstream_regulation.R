# 03_upstream_regulation.R
# TF activity (DoRothEA A/B/C + decoupleR ULM) in bulk merged matrices, TCGA-CESC and macrophages;
# TF-target correlation and curated upstream partner/ECM/TF correlation evidence.
suppressPackageStartupMessages({
  library(data.table)
  library(decoupleR)
  library(dorothea)
  library(limma)
  library(Seurat)
  library(Matrix)
})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
proj <- file.path(root, "多组学整合_巨胞饮")
up <- file.path(proj, "upgrade_261")
out_dir <- file.path(up, "03_upstream_regulation")
res_dir <- file.path(out_dir, "results"); dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
fig_dir <- file.path(out_dir, "figures"); dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
log_dir <- file.path(up, "logs")
sink(file.path(log_dir, "03_upstream_regulation.log"), split = TRUE)
cat("=== Upstream regulation:", as.character(Sys.time()), "===\n")

# DoRothEA A/B/C network
net <- as.data.frame(dorothea_hs)
net <- net[net$confidence %in% c("A", "B", "C"), c("tf", "target", "mor")]
colnames(net) <- c("source", "target", "mor")
net <- net[!duplicated(net[, c("source", "target")]), ]
cat("DoRothEA A/B/C edges:", nrow(net), " TFs:", length(unique(net$source)), "\n")
fwrite(net, file.path(res_dir, "DoRothEA_ABC_network.csv"))

# helper: long decoupleR output -> TF x sample matrix
ulm_matrix <- function(mat, minsize = 5) {
  r <- run_ulm(mat, net, .source = "source", .target = "target", .mor = "mor", minsize = minsize)
  r <- as.data.frame(r)
  # wide: rows source, cols condition
  w <- reshape(r[, c("source", "condition", "score", "p_value")],
               idvar = "source", timevar = "condition", direction = "wide")
  rownames(w) <- w$source
  score <- as.matrix(w[, grep("^score\\.", colnames(w)), drop = FALSE])
  colnames(score) <- sub("^score\\.", "", colnames(score))
  list(long = r, score = score)
}

# 1) GEO merged bulk TF activity, Tumor vs Normal
for (subtype in c("CSCC", "ADC")) {
  cat("\n--- GEO merged TF activity:", subtype, "---\n")
  mfile <- file.path(up, "01_bulk_reference", "results", paste0(subtype, "_ComBat.csv.gz"))
  x <- fread(mfile, data.table = FALSE)
  mat <- as.matrix(x[, -1, drop = FALSE]); rownames(mat) <- x[[1]]
  meta <- fread(file.path(up, "01_bulk_reference", "results", paste0(subtype, "_sample_metadata.csv")), data.table = FALSE)
  meta$sample <- paste(meta$Project, meta$GSM, sep = "_")
  meta <- meta[match(colnames(mat), meta$sample), , drop = FALSE]
  cat("mat", dim(mat), " meta", nrow(meta), " Type:", paste(names(table(meta$Type)), table(meta$Type), collapse = "; "), "\n")
  # restrict mat to network targets + keep expressed; run_ulm
  u <- ulm_matrix(mat, minsize = 5)
  fwrite(u$long, file.path(res_dir, paste0("GEO_", subtype, "_TF_activity_long.csv.gz")))
  sc <- u$score[, colnames(mat), drop = FALSE]
  fwrite(data.frame(tf = rownames(sc), sc, check.names = FALSE),
         file.path(res_dir, paste0("GEO_", subtype, "_TF_activity_matrix.csv.gz")))
  type <- factor(meta$Type, levels = c("Normal", "Tumor"))
  design <- model.matrix(~ 0 + type); colnames(design) <- c("Normal", "Tumor")
  fit <- lmFit(sc, design); fit2 <- eBayes(contrasts.fit(fit, makeContrasts(Tumor - Normal, levels = design)))
  tt <- topTable(fit2, coef = 1, number = Inf, sort.by = "none")
  tt$tf <- rownames(tt)
  tt <- tt[order(tt$P.Value), ]
  tt$FDR <- p.adjust(tt$P.Value, "BH")
  fwrite(tt, file.path(res_dir, paste0("GEO_", subtype, "_TF_diff_Tumor_vs_Normal.csv")))
  cat("Top differential TFs (", subtype, "):\n")
  print(head(tt[, c("tf", "logFC", "P.Value", "FDR")], 15))
  rm(x, mat, u, sc, fit, fit2); gc()
}

# 2) TCGA TF activity and correlation with targets
cat("\n=== TCGA TF activity ===\n")
ex <- readRDS(file.path(up, "04_downstream_chain", "data", "TCGA_CESC_expr_log2.rds"))
clin <- readRDS(file.path(up, "04_downstream_chain", "data", "TCGA_CESC_clinical.rds"))
common <- intersect(clin$sampleId, colnames(ex))
ex_sub <- ex[, common, drop = FALSE]
cat("TCGA expr subset:", dim(ex_sub), "\n")
u_tcga <- ulm_matrix(ex_sub, minsize = 5)
fwrite(u_tcga$long, file.path(res_dir, "TCGA_CESC_TF_activity_long.csv.gz"))
sc_tcga <- u_tcga$score[, common, drop = FALSE]
fwrite(data.frame(tf = rownames(sc_tcga), sc_tcga, check.names = FALSE),
       file.path(res_dir, "TCGA_CESC_TF_activity_matrix.csv.gz"))
rm(u_tcga); gc()

targets <- c("ITGB1", "ARPC1B", "ACTR2")
for (h in c("Squamous", "Adeno")) {
  hs <- ifelse(h == "Squamous", "CSCC", "ADC")
  dclin <- clin[clin$histology == h, , drop = FALSE]
  sam <- intersect(dclin$sampleId, colnames(sc_tcga))
  dclin <- dclin[match(sam, dclin$sampleId), , drop = FALSE]
  cat("\nTCGA subtype:", hs, "n=", length(sam), "\n")
  for (g in targets) {
    if (!g %in% rownames(ex_sub)) { cat("missing target", g, "\n"); next }
    x <- as.numeric(ex_sub[g, sam])
    y <- sc_tcga[, sam, drop = FALSE]
    cors <- lapply(rownames(y), function(tf) {
      yy <- as.numeric(y[tf, ])
      if (sd(yy) == 0) return(c(NA, NA))
      ct <- suppressWarnings(cor.test(yy, x, method = "spearman"))
      c(ct$estimate, ct$p.value)
    })
    cm <- do.call(rbind, cors)
    df <- data.frame(subtype = hs, target = g, tf = rownames(y),
                     n = length(sam), spearman_rho = cm[, 1], P = cm[, 2], stringsAsFactors = FALSE)
    df$FDR <- p.adjust(df$P, "BH")
    df <- df[order(df$P), ]
    fwrite(df, file.path(res_dir, paste0("TCGA_", hs, "_TF_", g, "_cor.csv")))
    cat("Top TF correlates with", g, "in", hs, ":\n")
    print(head(df[, c("tf", "spearman_rho", "P", "FDR")], 10))
  }
}

# 3) Single-cell macrophage TF activity
cat("\n=== Macrophage TF activity ===\n")
for (ds in c("SCC", "ADC")) {
  rds <- file.path(root, "scRNA_巨噬细胞巨胞饮", "results", paste0("macrophages_", ds, ".rds"))
  cat("\nLoading", ds, rds, "\n")
  obj <- readRDS(rds)
  dat <- GetAssayData(obj, assay = "RNA", layer = "data")
  # keep genes present in DoRothEA network and non-zero
  keep_g <- intersect(unique(net$target), rownames(dat))
  cat("genes in network:", length(keep_g), " cells:", ncol(dat), "\n")
  m <- as.matrix(dat[keep_g, , drop = FALSE])
  u <- ulm_matrix(m, minsize = 5)
  # long -> score matrix
  score <- reshape(u$long[, c("source", "condition", "score")], idvar = "source", timevar = "condition", direction = "wide")
  rownames(score) <- score$source
  score <- as.matrix(score[, grep("^score\\.", colnames(score)), drop = FALSE])
  colnames(score) <- sub("^score\\.", "", colnames(score))
  score <- score[, colnames(obj), drop = FALSE]
  saveRDS(score, file.path(res_dir, paste0("scTAM_", ds, "_TF_activity_matrix.rds")))
  meta <- obj[[]]
  type <- factor(meta$Type, levels = c("Control", "Treat"))
  # Wilcoxon per TF
  tf_stat <- lapply(rownames(score), function(tf) {
    x <- score[tf, ]
    wt <- suppressWarnings(wilcox.test(x[type == "Treat"], x[type == "Control"]))
    c(median_Treat = median(x[type == "Treat"]), median_Control = median(x[type == "Control"]),
      diff_median = median(x[type == "Treat"]) - median(x[type == "Control"]), P = wt$p.value)
  })
  st <- as.data.frame(do.call(rbind, tf_stat))
  st$tf <- rownames(score); rownames(st) <- NULL
  st$FDR <- p.adjust(st$P, "BH")
  st <- st[order(st$P), ]
  fwrite(st, file.path(res_dir, paste0("scTAM_", ds, "_TF_diff_Treat_vs_Control.csv")))
  cat("Top scTAM TFs", ds, ":\n"); print(head(st[, c("tf", "diff_median", "P", "FDR")], 12))
  # correlation with target expression across tumor macrophages (Treat only)
  use_cells <- colnames(obj)[obj$Type == "Treat"]
  for (g in targets) {
    if (!g %in% rownames(dat)) next
    xg <- as.numeric(dat[g, use_cells])
    cors <- lapply(rownames(score), function(tf) {
      suppressWarnings(cor(as.numeric(score[tf, use_cells]), xg, method = "spearman"))
    })
    vec <- unlist(cors)
    df <- data.frame(subtype = ds, target = g, tf = rownames(score), n = length(use_cells),
                     spearman_rho = vec, stringsAsFactors = FALSE)
    # p values via cor.test formula
    n <- length(use_cells); r <- df$spearman_rho
    tstat <- r * sqrt((n - 2) / pmax(1 - r^2, 1e-300))
    df$P <- 2 * pt(-abs(tstat), df = n - 2)
    df$FDR <- p.adjust(df$P, "BH")
    df <- df[order(df$P), ]
    fwrite(df, file.path(res_dir, paste0("scTAM_", ds, "_TF_", g, "_cor.csv")))
    cat("Top scTAM TF correlates", g, ds, ":\n"); print(head(df[, c("tf", "spearman_rho", "P", "FDR")], 8))
  }
  rm(obj, dat, m, u, score); gc()
}

# 4) Curated upstream partners/ECM/TF correlation evidence
cat("\n=== Curated upstream evidence ===\n")
curated <- list(
  ITGB1 = list(
    integrin_partner = c("ITGA1","ITGA2","ITGA3","ITGA4","ITGA5","ITGA6","ITGA7","ITGA8","ITGA9","ITGA10","ITGA11","ITGAV","ITGAM","ITGAX","ITGAL","ITGAD","ITGAE","ITGA2B"),
    ECM_ligand = c("COL1A1","COL1A2","COL3A1","COL4A1","COL4A2","COL5A1","COL5A2","COL6A1","COL6A2","COL6A3","FN1","LAMA1","LAMA2","LAMA4","LAMA5","LAMB1","LAMB2","LAMC1","LAMC2","THBS1","SPP1","TNC","VTN","COMP","FBN1"),
    TF = c("TGFB1","TGFB2","TGFB3","SNAI1","SNAI2","ZEB1","ZEB2","TWIST1","HIF1A","STAT3","RELA","NFKB1","MYC","JUN","FOS","SMAD2","SMAD3","SMAD4")
  ),
  ARPC1B = list(
    Arp23_complex = c("ACTR2","ACTR3","ACTR3B","ACTR3C","ARPC1A","ARPC1B","ARPC2","ARPC3","ARPC4","ARPC5","ARPC5L"),
    WAVE_regulator = c("WASF1","WASF2","WASF3","WASL","NCKAP1","NCKAP1L","CYFIP1","CYFIP2","ABI1","ABI2","BRK1","RAC1","RAC2","RAC3","CDC42","RHOA","RHOB","RHOC","IQGAP1","IQGAP2","PAK1","PAK2","WIPF1","WIPF2","CFL1","PFN1"),
    TF = c("SPI1","CEBPA","CEBPB","CEBPD","CEBPE","RUNX1","RUNX3","RELA","NFKB1","STAT1","STAT3","IRF1","IRF8","MYB","MAFB","JUN","FOS","ELF1","ETS1","ETS2")
  ),
  ACTR2 = list(
    Arp23_complex = c("ACTR2","ACTR3","ACTR3B","ACTR3C","ARPC1A","ARPC1B","ARPC2","ARPC3","ARPC4","ARPC5","ARPC5L"),
    WAVE_regulator = c("WASF1","WASF2","WASF3","WASL","NCKAP1","NCKAP1L","CYFIP1","CYFIP2","ABI1","ABI2","BRK1","RAC1","RAC2","RAC3","CDC42","RHOA","RHOB","RHOC","IQGAP1","IQGAP2","PAK1","PAK2","WIPF1","WIPF2","CFL1","PFN1"),
    TF = c("SPI1","CEBPA","CEBPB","CEBPD","CEBPE","RUNX1","RUNX3","RELA","NFKB1","STAT1","STAT3","IRF1","IRF8","MYB","MAFB","JUN","FOS","ELF1","ETS1","ETS2")
  )
)
# DoRothEA direct predicted TF->target list
tf_direct <- list()
for (g in names(curated)) {
  tfs <- unique(net$source[net$target == g])
  tf_direct[[g]] <- data.frame(target = g, direct_DoRothEA_TF = ifelse(length(tfs) > 0, paste(tfs, collapse = ";"), ""))
}
fwrite(do.call(rbind, tf_direct), file.path(res_dir, "DoRothEA_direct_TF_for_targets.csv"))
cat("DoRothEA direct TFs:\n"); print(do.call(rbind, tf_direct))

# TCGA correlation using full expression per subtype
evid <- list()
for (h in c("Squamous", "Adeno")) {
  hs <- ifelse(h == "Squamous", "CSCC", "ADC")
  sam <- intersect(clin$sampleId[clin$histology == h], colnames(ex))
  for (tg in names(curated)) {
    if (!tg %in% rownames(ex)) next
    xt <- as.numeric(ex[tg, sam])
    for (catg in names(curated[[tg]])) {
      gs <- intersect(curated[[tg]][[catg]], rownames(ex))
      for (g in gs) {
        xg <- as.numeric(ex[g, sam])
        if (sd(xg) == 0 || sd(xt) == 0) next
        ct <- suppressWarnings(cor.test(xg, xt, method = "spearman"))
        evid[[length(evid) + 1]] <- data.frame(target = tg, subtype = hs, category = catg,
                                               gene = g, source = "TCGA_CESC", n = length(sam),
                                               spearman_rho = as.numeric(ct$estimate), P = ct$p.value)
      }
    }
  }
}
# scTAM correlation (reload matrices? use saved TF matrix only for TFs; for partners use RDS objects sequentially)
for (ds in c("SCC", "ADC")) {
  rds <- file.path(root, "scRNA_巨噬细胞巨胞饮", "results", paste0("macrophages_", ds, ".rds"))
  obj <- readRDS(rds); dat <- GetAssayData(obj, assay = "RNA", layer = "data")
  use_cells <- colnames(obj)[obj$Type == "Treat"]
  for (tg in names(curated)) {
    if (!tg %in% rownames(dat)) next
    xt <- as.numeric(dat[tg, use_cells])
    for (catg in names(curated[[tg]])) {
      gs <- intersect(curated[[tg]][[catg]], rownames(dat))
      for (g in gs) {
        xg <- as.numeric(dat[g, use_cells])
        if (sd(xg) == 0 || sd(xt) == 0) next
        ct <- suppressWarnings(cor.test(xg, xt, method = "spearman"))
        evid[[length(evid) + 1]] <- data.frame(target = tg, subtype = ds, category = catg,
                                               gene = g, source = "scTAM_macrophage", n = length(use_cells),
                                               spearman_rho = as.numeric(ct$estimate), P = ct$p.value)
      }
    }
  }
  rm(obj, dat); gc()
}
ev <- do.call(rbind, evid)
ev$FDR <- p.adjust(ev$P, "BH")
ev <- ev[order(ev$target, ev$subtype, ev$source, ev$P), ]
fwrite(ev, file.path(res_dir, "upstream_curated_evidence_all.csv"))
cat("Wrote curated evidence rows:", nrow(ev), "\n")
cat("=== Done:", as.character(Sys.time()), "===\n")
sink()