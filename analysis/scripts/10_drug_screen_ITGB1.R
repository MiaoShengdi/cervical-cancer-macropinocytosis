# 10_drug_screen_ITGB1.R
# Drug screening for the ITGB1-associated TAM program using Enrichr:
#   - LINCS L1000 Chemical Perturbation up/down signatures
#   - DSigDB drug-gene sets
# Reversal logic:
#   ITGB1-high-associated genes (cor > 0) queried against LINCS perturbation DOWN
#   ITGB1-low-associated genes  (cor < 0) queried against LINCS perturbation UP
# A drug reversing both directions is prioritized.
# Also screens the 63-gene CSCC virtual-perturbation program (direction-agnostic).

project_dir <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮"
suppressPackageStartupMessages({
  library(enrichR)
})
out_dir <- file.path(project_dir, "results", "drug_screen")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

run_enrichr_safe <- function(genes, dbs, tag, sleep = 2) {
  res <- NULL
  for (i in 1:4) {
    res <- tryCatch({
      enrichr(unique(genes), dbs)
    }, error = function(e) {
      cat("Enrichr error for", tag, ":", conditionMessage(e), "\n")
      NULL
    })
    if (!is.null(res)) break
    Sys.sleep(5 * i)
  }
  if (is.null(res)) return(NULL)
  saveRDS(res, file.path(out_dir, paste0(tag, "_raw.rds")))
  for (db in names(res)) {
    df <- res[[db]]
    if (is.data.frame(df) && nrow(df) > 0) {
      write.csv(df, file.path(out_dir, paste0(tag, "_", db, ".csv")), row.names = FALSE)
    }
  }
  Sys.sleep(sleep)
  res
}

# ---- Input signatures from ITGB1 co-expression ----
sig <- list()
for (ds in c("CSCC", "ADC")) {
  cor_df <- read.csv(file.path(project_dir, "results", "ITGB1_TAM_signature", paste0("ITGB1_TAM_correlation_", ds, ".csv")))
  names(cor_df)[2] <- "cor_ITGB1"
  cor_df <- cor_df[cor_df$gene != "ITGB1" & !is.na(cor_df$cor_ITGB1), ]
  cor_df <- cor_df[order(cor_df$cor_ITGB1, decreasing = TRUE), ]
  pos <- head(cor_df$gene, 150)
  neg <- head(rev(cor_df$gene), 150)
  sig[[ds]] <- list(pos = pos, neg = neg, cor = cor_df)
  writeLines(pos, file.path(out_dir, paste0("input_", ds, "_ITGB1_pos_top150.txt")))
  writeLines(neg, file.path(out_dir, paste0("input_", ds, "_ITGB1_neg_top150.txt")))
  cat(ds, "pos top5:", paste(head(pos, 5), collapse = ", "),
      "| neg top5:", paste(head(neg, 5), collapse = ", "), "\n")
}

# ---- Enrichr queries ----
lincs_down <- "LINCS_L1000_Chem_Pert_down"
lincs_up <- "LINCS_L1000_Chem_Pert_up"
dsigdb <- "DSigDB"
all_res <- list()

for (ds in c("CSCC", "ADC")) {
  cat("\n====", ds, "drug queries ====\n")
  # positive ITGB1-associated genes: seek drugs that DOWN-regulate them
  r1 <- run_enrichr_safe(sig[[ds]]$pos, c(lincs_down, dsigdb), paste0("drug_", ds, "_pos_vs_LINCSdown_DSigDB"))
  # negative ITGB1-associated genes: seek drugs that UP-regulate them
  r2 <- run_enrichr_safe(sig[[ds]]$neg, c(lincs_up, dsigdb), paste0("drug_", ds, "_neg_vs_LINCSup_DSigDB"))
  all_res[[paste0(ds, "_pos")]] <- r1
  all_res[[paste0(ds, "_neg")]] <- r2
}

# ---- CSCC virtual perturbation 63-gene program ----
vp_file <- file.path(project_dir, "results", "virtual_perturbation", "ITGB1_CSCC_KO_sigDiff.txt")
if (file.exists(vp_file)) {
  vp <- read.delim(vp_file, check.names = FALSE)
  vp_genes <- unique(vp$gene)
  writeLines(vp_genes, file.path(out_dir, "input_CSCC_virtual_perturbation_63genes.txt"))
  cat("\nCSCC virtual perturbation genes:", length(vp_genes), "\n")
  r3 <- run_enrichr_safe(vp_genes, c(lincs_up, lincs_down, dsigdb), "drug_CSCC_virtual_perturbation")
  all_res[["CSCC_vp"]] <- r3
}

# ---- Summarize top terms ----
summarize_res <- function(r, tag) {
  if (is.null(r)) return(data.frame())
  out <- list()
  for (db in names(r)) {
    df <- r[[db]]
    if (!is.data.frame(df) || nrow(df) == 0) next
    df$query <- tag
    df$library <- db
    out[[db]] <- df
  }
  if (length(out) == 0) return(data.frame())
  bind <- do.call(rbind, lapply(out, function(x) {
    cols <- intersect(c("query", "library", "Term", "Overlap", "P.value", "Adjusted.P.value",
                        "Odds.Ratio", "Combined.Score", "Genes", "Old.P.value", "Old.Adjusted.P.value"),
                      colnames(x))
    x[, cols, drop = FALSE]
  }))
  rownames(bind) <- NULL
  bind
}

summary_list <- list()
for (nm in names(all_res)) {
  summary_list[[nm]] <- summarize_res(all_res[[nm]], nm)
}
drug_summary <- do.call(rbind, summary_list)
write.csv(drug_summary, file.path(out_dir, "drug_screen_summary_all.csv"), row.names = FALSE)
cat("\nCombined drug summary rows:", nrow(drug_summary), "\n")
if (nrow(drug_summary) > 0) {
  print(head(drug_summary[order(drug_summary$Adjusted.P.value), ], 15))
}
cat("DONE\n")