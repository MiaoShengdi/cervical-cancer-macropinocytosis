# 09_pathway_virtual_perturbation.R
# Pathway inference from ITGB1 virtual perturbation in tumor macrophages:
# (1) fgsea on full ranked perturbation statistics (Z; higher = stronger network rewiring)
# (2) ORA on significant perturbed genes (p.adj < 0.05), background = 1500 network genes
# (3) annotate perturbed genes with co-expression direction vs ITGB1 in tumor macrophages

project_dir <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮"
suppressPackageStartupMessages({
  library(msigdbr)
  library(fgsea)
  library(clusterProfiler)
  library(dplyr)
})
out_dir <- file.path(project_dir, "results", "pathway_virtual_perturbation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Gene sets
h <- msigdbr(species = "Homo sapiens", collection = "H") %>%
  dplyr::select(gs_name, gene_symbol) %>% distinct()
c2_reactome <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME") %>%
  dplyr::select(gs_name, gene_symbol) %>% distinct()
c2_kegg <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY") %>%
  dplyr::select(gs_name, gene_symbol) %>% distinct()
c5_gobp <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP") %>%
  dplyr::select(gs_name, gene_symbol) %>% distinct()

gs_list <- list(
  Hallmark = h,
  Reactome = c2_reactome,
  KEGG = c2_kegg,
  GO_BP = c5_gobp
)
gs_sets <- lapply(gs_list, function(df) split(df$gene_symbol, df$gs_name))

run_fgsea <- function(rank_df, collection_name, sets, out_prefix) {
  ranks <- rank_df$Z
  names(ranks) <- rank_df$gene
  ranks <- sort(ranks, decreasing = TRUE)
  set.seed(123)
  fg <- fgsea(pathways = sets, stats = ranks, minSize = 10, maxSize = 500, eps = 0)
  fg <- as.data.frame(fg)
  fg$leadingEdge <- sapply(fg$leadingEdge, function(x) paste(x, collapse = "/"))
  fg <- fg[order(fg$pval), ]
  write.csv(fg, file.path(out_dir, paste0(out_prefix, "_", collection_name, "_fgsea.csv")), row.names = FALSE)
  fg
}

run_ora <- function(genes, universe, t2g, out_prefix) {
  kk <- enricher(gene = genes, universe = universe, TERM2GENE = t2g,
                 pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 5, maxGSSize = 500)
  if (is.null(kk)) return(data.frame())
  res <- as.data.frame(kk)
  res <- res[order(res$pvalue), ]
  write.csv(res, file.path(out_dir, paste0(out_prefix, "_ORA.csv")), row.names = FALSE)
  res
}

datasets <- c("CSCC", "ADC")
all_summary <- list()

for (ds in datasets) {
  cat("\n=================", ds, "=================\n")
  ko <- read.csv(file.path(project_dir, "results", "virtual_perturbation", paste0("ITGB1_", ds, "_KO_diffRegulation.csv")))
  oe <- read.csv(file.path(project_dir, "results", "virtual_perturbation", paste0("ITGB1_", ds, "_OE_diffRegulation.csv")))
  cor_df <- read.csv(file.path(project_dir, "results", "ITGB1_TAM_signature", paste0("ITGB1_TAM_correlation_", ds, ".csv")))
  names(cor_df)[2] <- "cor_ITGB1"
  ko <- merge(ko, cor_df, by = "gene", all.x = TRUE)
  oe <- merge(oe, cor_df, by = "gene", all.x = TRUE)
  ko$direction_by_cor <- ifelse(ko$cor_ITGB1 > 0.05, "positive_with_ITGB1",
                                ifelse(ko$cor_ITGB1 < -0.05, "negative_with_ITGB1", "weak"))
  write.csv(ko, file.path(out_dir, paste0("ITGB1_", ds, "_KO_annotated.csv")), row.names = FALSE)
  write.csv(oe, file.path(out_dir, paste0("ITGB1_", ds, "_OE_annotated.csv")), row.names = FALSE)

  sig_ko <- ko$gene[ko$p.adj < 0.05]
  sig_oe <- oe$gene[oe$p.adj < 0.05]
  cat(ds, "KO sig:", length(sig_ko), "OE sig:", length(sig_oe),
      "overlap:", length(intersect(sig_ko, sig_oe)), "\n")
  cat("Direction among KO sig (|cor|>0.05): pos=",
      sum(ko$p.adj < 0.05 & ko$cor_ITGB1 > 0.05),
      " neg=", sum(ko$p.adj < 0.05 & ko$cor_ITGB1 < -0.05), "\n")

  # fgsea on full ranked list
  for (nm in names(gs_sets)) {
    fg <- run_fgsea(ko, nm, gs_sets[[nm]], paste0("ITGB1_", ds))
    top <- fg %>% filter(padj < 0.25) %>% head(10)
    cat(ds, nm, "fgsea padj<0.25:", sum(fg$padj < 0.25), "\n")
    if (nrow(top) > 0) print(top[, c("pathway", "NES", "pval", "padj", "size")])
    all_summary[[paste(ds, nm, sep = "_")]] <- if (nrow(top) > 0) {
      data.frame(dataset = ds, collection = nm, top[, c("pathway", "NES", "pval", "padj", "size")])
    } else data.frame()
  }

  # ORA: sig genes; if <10 genes, also exploratory top 63 by Z
  t2g_all <- bind_rows(
    h %>% mutate(collection = "Hallmark"),
    c2_reactome %>% mutate(collection = "Reactome"),
    c2_kegg %>% mutate(collection = "KEGG"),
    c5_gobp %>% mutate(collection = "GO_BP")
  ) %>% dplyr::rename(term = gs_name, gene = gene_symbol) %>%
    dplyr::select(term, gene, collection) %>% distinct()
  universe <- ko$gene
  if (length(sig_ko) >= 10) {
    ora <- run_ora(sig_ko, universe, t2g_all[, c("term", "gene")], paste0("ITGB1_", ds, "_sig"))
    cat(ds, "ORA sig terms p<0.05:", sum(ora$pvalue < 0.05, na.rm = TRUE), "\n")
  } else {
    cat(ds, "only", length(sig_ko), "sig genes; skipping ORA on sig set\n")
  }
  top63 <- ko$gene[order(ko$Z, decreasing = TRUE)][1:min(63, nrow(ko))]
  ora_top <- run_ora(top63, universe, t2g_all[, c("term", "gene")], paste0("ITGB1_", ds, "_top63"))
  cat(ds, "ORA top63 terms p<0.05:", sum(ora_top$pvalue < 0.05, na.rm = TRUE), "\n")
  if (nrow(ora_top) > 0) print(head(ora_top[, c("ID", "pvalue", "p.adjust", "Count")], 8))

  all_summary[[paste0(ds, "_ORA_sig")]] <- if (exists("ora") && nrow(ora) > 0) {
    data.frame(dataset = ds, collection = "ORA_sig", ora[, c("ID", "pvalue", "p.adjust", "Count")])
  } else data.frame()
  all_summary[[paste0(ds, "_ORA_top63")]] <- if (nrow(ora_top) > 0) {
    data.frame(dataset = ds, collection = "ORA_top63", ora_top[, c("ID", "pvalue", "p.adjust", "Count")])
  } else data.frame()
  rm(ora); invisible(gc())
}

summary_df <- bind_rows(all_summary)
write.csv(summary_df, file.path(out_dir, "pathway_summary_top.csv"), row.names = FALSE)
cat("\nSummary rows:", nrow(summary_df), "\n")
cat("DONE\n")