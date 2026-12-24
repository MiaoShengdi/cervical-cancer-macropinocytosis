# Per-cohort gene-level limma + inverse-variance meta (fixed + DL random effects)
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(metafor)
})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
proj <- file.path(root, "多组学整合_巨胞饮")
proc <- file.path(proj, "data", "processed")
up <- file.path(proj, "upgrade_261")
opt <- file.path(up, "optimization_v2", "01_bulk_gene_level_meta")
inp <- file.path(opt, "inputs")
res_dir <- file.path(opt, "results"); dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
out_tab <- file.path(opt, "tables"); dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)

read_cohort <- function(gse, expr_file, meta_file, ds, tumor_codes, normal_codes = c("Normal")) {
  d <- fread(expr_file, data.table = FALSE)
  gene_col <- colnames(d)[1]
  d[[gene_col]] <- as.character(d[[gene_col]])
  # collapse duplicate symbols by probe/gene with max mean
  d$.mean <- rowMeans(d[, -1, drop = FALSE], na.rm = TRUE)
  d <- d[order(-d$.mean), , drop = FALSE]
  d <- d[!duplicated(d[[gene_col]]), , drop = FALSE]
  d$.mean <- NULL
  rownames(d) <- d[[gene_col]]
  mat <- as.matrix(d[, -1, drop = FALSE]); storage.mode(mat) <- "numeric"
  meta <- fread(meta_file, data.table = FALSE)
  if (gse == "GSE39001_GPL6244") {
    # metadata has GSM column and group
    rownames(meta) <- meta$GSM
  } else {
    rownames(meta) <- meta$GSM
  }
  cols <- intersect(colnames(mat), rownames(meta))
  mat <- mat[, cols, drop = FALSE]
  grp <- meta[cols, "group"]
  keep <- grp %in% c(tumor_codes, normal_codes)
  mat <- mat[, keep, drop = FALSE]; grp <- factor(grp[keep], levels = c(normal_codes, tumor_codes))
  if (length(unique(grp)) < 2) return(NULL)
  design <- model.matrix(~0 + grp); colnames(design) <- levels(grp)
  fit <- lmFit(mat, design)
  cm <- makeContrasts(contrasts = paste0(tumor_codes[1], " - ", normal_codes[1]), levels = design)
  fit2 <- eBayes(contrasts.fit(fit, cm))
  tt <- topTable(fit2, number = Inf, sort.by = "none")
  se <- sqrt(fit2$s2.post) * fit2$stdev.unscaled[, 1]
  out <- data.frame(gene = rownames(tt), logFC = tt$logFC, SE = as.numeric(se),
                    t = tt$t, P = tt$P.Value, adj.P = tt$adj.P.Val,
                    n_tumor = sum(grp == tumor_codes[1]), n_normal = sum(grp == normal_codes[1]),
                    dataset = gse, stringsAsFactors = FALSE)
  out <- out[is.finite(out$logFC) & is.finite(out$SE) & out$SE > 0, ]
  out$adj.P <- p.adjust(out$P, "BH")
  out
}

specs <- list(
  list(gse = "GSE39001", ds = "CSCC", expr = file.path(proc, "GSE39001_GPL201_symbol_expr.csv"),
       meta = file.path(proc, "GSE39001_GPL201_metadata.csv"), tumor = "CSCC"),
  list(gse = "GSE39001", ds = "ADC", expr = file.path(proc, "GSE39001_GPL201_symbol_expr.csv"),
       meta = file.path(proc, "GSE39001_GPL201_metadata.csv"), tumor = "ADC"),
  list(gse = "GSE9750", ds = "CSCC", expr = file.path(proc, "GSE9750_symbol_expr.csv"),
       meta = file.path(proc, "GSE9750_metadata.csv"), tumor = "CSCC"),
  list(gse = "GSE7803", ds = "CSCC", expr = file.path(proc, "GSE7803_symbol_expr.csv"),
       meta = file.path(proc, "GSE7803_metadata.csv"), tumor = "CSCC"),
  list(gse = "GSE6473", ds = "CSCC", expr = file.path(inp, "GSE6473_plus_ITGB1_symbol_expr.csv"),
       meta = file.path(proc, "GSE6473_metadata.csv"), tumor = "CSCC"),
  list(gse = "GSE6473", ds = "ADC", expr = file.path(inp, "GSE6473_plus_ITGB1_symbol_expr.csv"),
       meta = file.path(proc, "GSE6473_metadata.csv"), tumor = "ADC"),
  list(gse = "GSE145372", ds = "ADC", expr = file.path(proc, "GSE145372_symbol_expr.csv"),
       meta = file.path(proc, "GSE145372_metadata.csv"), tumor = "ADC"),
  list(gse = "GSE39001_GPL6244", ds = "CSCC_sens", expr = file.path(inp, "GSE39001_GPL6244_symbol_expr.csv"),
       meta = file.path(inp, "GSE39001_GPL6244_metadata.csv"), tumor = "CSCC")
)

per <- list(); key <- list()
for (s in specs) {
  k <- paste(s$gse, s$ds, sep = "_")
  cat("Running limma:", k, "\n")
  out <- read_cohort(s$gse, s$expr, s$meta, s$ds, s$tumor)
  if (is.null(out)) next
  per[[k]] <- out
  fwrite(out, file.path(res_dir, paste0(k, "_limma.csv")))
  for (g in c("ITGB1", "ACTR2", "ARPC1B")) {
    r <- out[out$gene == g, ]
    if (nrow(r)) key[[paste(k, g)]] <- r
  }
  cat(" ", s$gse, s$ds, "genes:", nrow(out), "DEG(|logFC|>0.585 & adj.P<0.05):",
      sum(abs(out$logFC) > 0.585 & out$adj.P < 0.05), "\n")
}

meta_analysis <- function(tab_list, label) {
  # Vectorized fixed-effect inverse-variance and DerSimonian-Laird random-effects meta
  studies <- names(tab_list)
  genes <- sort(unique(unlist(lapply(tab_list, function(x) x$gene))))
  nS <- length(studies)
  Y <- matrix(NA_real_, nrow = length(genes), ncol = nS, dimnames = list(genes, studies))
  SE <- Y
  for (j in seq_along(studies)) {
    x <- tab_list[[j]]
    x <- x[is.finite(x$logFC) & is.finite(x$SE) & x$SE > 0, ]
    idx <- match(x$gene, genes)
    Y[idx, j] <- x$logFC
    SE[idx, j] <- x$SE
  }
  k <- rowSums(!is.na(Y))
  w <- 1 / SE^2
  sw <- rowSums(w, na.rm = TRUE)
  bf <- rowSums(w * Y, na.rm = TRUE) / sw
  sef <- sqrt(1 / sw)
  pf <- 2 * pnorm(-abs(bf / sef))
  Q <- rowSums(w * (Y - bf)^2, na.rm = TRUE)
  dfk <- k - 1
  C <- sw - rowSums(w^2, na.rm = TRUE) / sw
  tau2 <- ifelse(k >= 2, pmax(0, (Q - dfk) / C), 0)
  wr <- 1 / (SE^2 + tau2)
  swr <- rowSums(wr, na.rm = TRUE)
  br <- rowSums(wr * Y, na.rm = TRUE) / swr
  ser <- sqrt(1 / swr)
  pr <- 2 * pnorm(-abs(br / ser))
  I2 <- ifelse(k >= 2 & Q > 0, pmax(0, (Q - dfk) / Q) * 100, NA_real_)
  # random effects only for k>=2 (same as fixed for k=1)
  br[k < 2] <- NA_real_; ser[k < 2] <- NA_real_; pr[k < 2] <- NA_real_
  cohorts <- apply(!is.na(Y), 1, function(z) paste(studies[z], collapse = ";"))
  out <- data.frame(gene = genes, k = as.integer(k), cohorts = cohorts,
                    logFC_fixed = as.numeric(bf), SE_fixed = as.numeric(sef), P_fixed = as.numeric(pf),
                    logFC_random = as.numeric(br), SE_random = as.numeric(ser), P_random = as.numeric(pr),
                    I2 = as.numeric(I2), tau2 = as.numeric(tau2), stringsAsFactors = FALSE)
  out$adj.P_fixed <- p.adjust(out$P_fixed, "BH")
  out$adj.P_random <- p.adjust(ifelse(is.na(out$P_random), 1, out$P_random), "BH")
  out$label <- label
  out
}

cscc_list <- per[c("GSE39001_CSCC", "GSE9750_CSCC", "GSE7803_CSCC", "GSE6473_CSCC")]
adc_discovery <- per[c("GSE39001_ADC", "GSE6473_ADC")]
adc_extended <- per[c("GSE39001_ADC", "GSE6473_ADC", "GSE145372_ADC")]
cscc_gpl6244_sens <- per[c("GSE39001_CSCC", "GSE9750_CSCC", "GSE7803_CSCC", "GSE6473_CSCC", "GSE39001_GPL6244_CSCC_sens")]
meta_cscc <- meta_analysis(cscc_list, "CSCC_primary")
meta_adc_dis <- meta_analysis(adc_discovery, "ADC_discovery_GSE39001_GSE6473")
meta_adc_ext <- meta_analysis(adc_extended, "ADC_extended_with_GSE145372")
meta_cscc_sens <- meta_analysis(cscc_gpl6244_sens, "CSCC_with_GPL6244_sensitivity")
fwrite(meta_cscc, file.path(res_dir, "meta_CSCC_gene_level.csv.gz"))
fwrite(meta_adc_dis, file.path(res_dir, "meta_ADC_discovery_gene_level.csv.gz"))
fwrite(meta_adc_ext, file.path(res_dir, "meta_ADC_extended_gene_level.csv.gz"))
fwrite(meta_cscc_sens, file.path(res_dir, "meta_CSCC_with_GPL6244_sensitivity.csv.gz"))

# candidate summary: per-cohort + meta rows for 3 candidates
cand_genes <- c("ITGB1", "ACTR2", "ARPC1B")
keydf <- do.call(rbind, key); rownames(keydf) <- NULL
keydf$analysis <- "per_cohort_limma"
meta_all <- rbind(meta_cscc, meta_adc_dis, meta_adc_ext, meta_cscc_sens)
metac <- meta_all[meta_all$gene %in% cand_genes, ]
cand <- merge(keydf[, c("dataset", "gene", "logFC", "SE", "t", "P", "adj.P", "n_tumor", "n_normal")],
              data.frame(gene = cand_genes), by = "gene", all.y = FALSE)
cand$analysis <- "per_cohort_limma"
write.csv(cand, file.path(out_tab, "candidate_recovery_per_cohort.csv"), row.names = FALSE)
write.csv(metac, file.path(out_tab, "candidate_recovery_meta.csv"), row.names = FALSE)

# 110 MP summary across meta layers
mp <- unique(toupper(trimws(readLines(file.path(root, "巨胞饮相关基因列表.txt"), warn = FALSE))))
mp <- mp[mp != ""]
mp_summary <- data.frame(gene = mp, stringsAsFactors = FALSE)
for (nm in c("CSCC_primary", "ADC_discovery", "ADC_extended", "CSCC_with_GPL6244_sensitivity")) {
  m <- meta_all[meta_all$label == nm, ]
  names(m)[names(m) %in% c("k", "logFC_fixed", "P_fixed", "adj.P_fixed", "logFC_random", "P_random", "adj.P_random", "I2", "cohorts")] <-
    paste0(nm, "_", names(m)[names(m) %in% c("k", "logFC_fixed", "P_fixed", "adj.P_fixed", "logFC_random", "P_random", "adj.P_random", "I2", "cohorts")])
  mp_summary <- merge(mp_summary, m[, grep(paste0("^", nm, "_|^gene$"), colnames(m)), drop = FALSE], by = "gene", all.x = TRUE)
}
write.csv(mp_summary, file.path(out_tab, "MP110_gene_level_meta_summary.csv"), row.names = FALSE)

cat("\nCandidate per-cohort:\n"); print(cand[, c("dataset", "gene", "logFC", "SE", "P", "adj.P", "n_tumor", "n_normal")], row.names = FALSE)
cat("\nCandidate meta:\n"); print(metac[, c("label", "gene", "k", "cohorts", "logFC_fixed", "P_fixed", "logFC_random", "P_random", "I2")], row.names = FALSE)
cat("\nSaved meta and candidate tables in", opt, "\n")