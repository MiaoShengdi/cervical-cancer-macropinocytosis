# Annotate 450K promoter/body probes for all nine screen-positive genes.
suppressPackageStartupMessages({
  library(data.table)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
base <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
outdir <- file.path(base, "08_manuscript/v41_high_density/source_tables")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
data(Other)
ann <- as.data.table(as.data.frame(Other), keep.rownames = "probe")
targets <- c("GSK3B","ARPC1B","PIK3CA","ITGB1","SLC38A7","ARPC5","PARD6B","CTNNB1","DHODH")
res <- list()
for (g in targets) {
  idx <- which(vapply(strsplit(ann$UCSC_RefGene_Name, ";", fixed = TRUE), function(x) g %in% trimws(x), logical(1)))
  if (length(idx) == 0) next
  d <- ann[idx, .(probe, UCSC_RefGene_Name, UCSC_RefGene_Group)]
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
fwrite(out, file.path(outdir, "v41_methylation_probes_9genes.csv"))
cat("probes per gene:\n"); print(out[, .(n_probes = .N, n_promoter = sum(is_promoter), n_body = sum(is_body)), by = gene])
cat("total:", nrow(out), "\n")