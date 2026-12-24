# Annotate 450K probes for target genes (ITGB1, ARPC1B, ACTR2)
suppressPackageStartupMessages({
  library(data.table)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
v4 <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v4"
outdir <- file.path(v4, "01_tcga_multiomics", "tables"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
data(Other)
ann <- as.data.table(as.data.frame(Other), keep.rownames = "probe")
targets <- c("ITGB1", "ARPC1B", "ACTR2")
res <- list()
for (g in targets) {
  # match gene as an exact token in semicolon-delimited UCSC_RefGene_Name
  idx <- which(vapply(strsplit(ann$UCSC_RefGene_Name, ";", fixed = TRUE), function(x) g %in% trimws(x), logical(1)))
  if (length(idx) == 0) next
  d <- ann[idx, .(probe, UCSC_RefGene_Name, UCSC_RefGene_Group)]
  # split paired gene/group tokens and keep rows relevant to target
  rows <- lapply(seq_len(nrow(d)), function(i) {
    genes <- trimws(strsplit(d$UCSC_RefGene_Name[i], ";", fixed = TRUE)[[1]])
    groups <- trimws(strsplit(d$UCSC_RefGene_Group[i], ";", fixed = TRUE)[[1]])
    n <- max(length(genes), length(groups)); length(genes) <- n; length(groups) <- n
    keep <- which(genes == g)
    if (length(keep) == 0) return(NULL)
    data.table(gene = g, group = paste(unique(groups[keep]), collapse = ";"))
  })
  rows <- rbindlist(rows, fill = TRUE)
  if (nrow(rows) == 0) next
  d2 <- cbind(d[, .(probe)], rows)
  d2[, is_promoter := grepl("TSS1500|TSS200|5'UTR|1stExon", group)]
  d2[, is_body := grepl("Body", group)]
  res[[g]] <- unique(d2)
}
out <- rbindlist(res, fill = TRUE)
fwrite(out, file.path(outdir, "methylation_probes_target.csv"))
cat("probes per gene:\n"); print(out[, .(n_probes = .N, n_promoter = sum(is_promoter), n_body = sum(is_body)), by = gene])
cat("total:", nrow(out), "\n")