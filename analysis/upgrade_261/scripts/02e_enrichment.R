# 02e_enrichment.R
# FGSEA on perturbation magnitude rank (Z; directionless) + ORA on shared significant genes
suppressPackageStartupMessages({
  library(data.table); library(fgsea); library(clusterProfiler); library(msigdbr); library(dplyr)
})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
resdir <- file.path(root, "02_virtual_perturbation/results")
outdir <- file.path(root, "02_virtual_perturbation/tables/enrichment")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# MSigDB collections
msig <- list()
msig$Hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
for (sub in c("CP:REACTOME", "CP:KEGG_LEGACY", "CP:KEGG")) {
  x <- tryCatch(msigdbr(species = "Homo sapiens", collection = "C2", subcollection = sub), error = function(e) NULL)
  if (!is.null(x) && nrow(x) > 0) { msig$KEGG <- x; break }
}
msig$GO_BP <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
msig <- msig[sapply(msig, function(x) !is.null(x) && nrow(x) > 0)]
cat("Collections:", paste(names(msig), sapply(msig, nrow), sep = ":", collapse = "; "), "\n")

jobs <- list(c("SCC", "ITGB1"), c("ADC", "ARPC1B"), c("ADC", "ACTR2"), c("ADC", "ITGB1"))
for (ds_tag in c("SCC ITGB1 sens3000", "ADC ARPC1B sens3000")) NULL # placeholder

run_one <- function(ds, target, tag = "main5000") {
  f <- file.path(resdir, sprintf("%s_%s_%s_KO_full.csv", ds, tag, target))
  if (!file.exists(f)) f <- file.path(resdir, sprintf("%s_%s_%s_OE_full.csv", ds, tag, target))
  if (!file.exists(f)) { cat("missing", ds, target, "\n"); return(NULL) }
  d <- fread(f)
  setorder(d, -Z)
  stats <- setNames(d$Z, d$gene)
  stats <- stats[is.finite(stats)]
  allg <- names(stats)
  sig <- d[gene != target & p.adj < 0.05, gene]
  out <- list()
  for (nm in names(msig)) {
    m <- msig[[nm]]
    t2g <- unique(as.data.frame(m)[, c("gs_name", "gene_symbol")])
    t2g <- t2g[t2g$gene_symbol %in% allg, ]
    set.seed(1)
    fg <- tryCatch(fgseaMultilevel(pathways = split(t2g$gene_symbol, t2g$gs_name), stats = stats,
                                    minSize = 10, maxSize = 500, eps = 0, nproc = 1),
                   error = function(e) { message(nm, " fgsea err: ", conditionMessage(e)); NULL })
    if (!is.null(fg)) {
      fg <- as.data.frame(fg); fg$collection <- nm
      fwrite(fg, file.path(outdir, sprintf("fgsea_%s_%s_%s.csv", ds, target, nm)))
      out[[paste0("fgsea_", nm)]] <- fg
    }
    ora <- tryCatch(enricher(gene = sig, universe = allg, TERM2GENE = t2g, pvalueCutoff = 0.05,
                              qvalueCutoff = 0.25, minGSSize = 10, maxGSSize = 500, pAdjustMethod = "BH"),
                    error = function(e) NULL)
    if (!is.null(ora) && nrow(as.data.frame(ora)) > 0) {
      o <- as.data.frame(ora); o$collection <- nm
      fwrite(o, file.path(outdir, sprintf("ora_%s_%s_%s.csv", ds, target, nm)))
      out[[paste0("ora_", nm)]] <- o
    }
  }
  # concise summary
  sm <- list()
  for (nm in names(out)) {
    x <- out[[nm]]
    if (startsWith(nm, "fgsea_")) {
      x <- x[x$padj < 0.05, ]
      if (nrow(x) > 0) { x <- x[order(x$padj), ]
        sm[[nm]] <- data.frame(type = "fgsea", collection = sub("fgsea_", "", nm), term = x$pathway[1:min(15, nrow(x))],
                               stat = x$NES[1:min(15, nrow(x))], padj = x$padj[1:min(15, nrow(x))], size = x$size[1:min(15, nrow(x))])
      }
    } else {
      x <- x[order(x$p.adjust), ]
      sm[[nm]] <- data.frame(type = "ORA", collection = sub("ora_", "", nm), term = x$ID[1:min(15, nrow(x))],
                             stat = x$Count[1:min(15, nrow(x))], padj = x$p.adjust[1:min(15, nrow(x))], size = x$Count[1:min(15, nrow(x))])
    }
  }
  if (length(sm)) {
    s <- do.call(rbind, sm)
    s$subtype <- ds; s$target <- target; s$tag <- tag
    fwrite(s, file.path(outdir, sprintf("summary_%s_%s_%s.csv", ds, target, tag)))
    cat("\n==", ds, target, "sig genes:", length(sig), "==\n")
    print(s %>% filter(grepl("Hallmark|KEGG", collection)) %>% head(12))
  }
}
for (j in jobs) run_one(j[1], j[2], "main5000")
run_one("SCC", "ITGB1", "sens3000")
run_one("ADC", "ARPC1B", "sens3000")
cat("done\n")