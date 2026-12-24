# Score the independent-section C6_like/C7_like signatures in GSE44001 (early-stage CSCC DFS; v15 exploratory).
suppressPackageStartupMessages({library(survival)})
BASE <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
V8 <- file.path(BASE, "optimization_v8_public_validation")
OUT <- file.path(V8, "results/state_signature_validation")
DATA <- file.path(V8, "data/GSE44001")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

# 1. platform annotation (GPL14951)
pf <- file.path(DATA, "GPL14951_family.soft.gz")
con <- gzfile(pf, "r"); invisible(readLines(con, n=8992)); hdr <- readLines(con, n=1)
rows <- character(0)
repeat {
  x <- readLines(con, n=5000); if (!length(x)) break
  end <- grep("^!platform_table_end", x)
  if (length(end)) { rows <- c(rows, x[seq_len(end[1]-1)]); break }
  rows <- c(rows, x); if (length(rows) > 200000) break
}
close(con)
plat <- read.delim(text=c(hdr, rows), header=TRUE, quote="", comment.char="", check.names=FALSE)
cat("platform rows:", nrow(plat), "\n")
pmap <- data.frame(probe=plat$ID, symbol=trimws(plat$Symbol), stringsAsFactors=FALSE)
pmap <- pmap[pmap$symbol != "" & !is.na(pmap$symbol), ]
write.csv(pmap, file.path(OUT, "GPL14951_probe_symbol.csv"), row.names=FALSE)
cat("probe-symbol pairs:", nrow(pmap), "\n")

# 2. series matrix
sf <- file.path(DATA, "GSE44001_series_matrix.txt.gz")
con <- gzfile(sf, "r"); line_no <- 0; header_line <- NA_integer_
repeat {
  x <- readLines(con, n=1); if (!length(x)) break
  line_no <- line_no + 1
  if (grepl('^"ID_REF"', x)) { header_line <- line_no; break }
}
close(con)
cat("series matrix header line:", header_line, "\n")
expr <- read.delim(gzfile(sf), skip=header_line - 1, header=TRUE, quote="\"", comment.char="", check.names=FALSE, nrows=100000)
cat("series matrix dim:", nrow(expr), ncol(expr), "\n")
expr <- expr[grepl("^ILMN_", expr[[1]]), ]
cat("probe rows:", nrow(expr), "sample columns:", ncol(expr)-1, "\n")
sig <- read.csv(file.path(OUT, "state_signature_top_genes.csv"))
sig6 <- sig$gene[sig$signature == "C6_like"]; sig7 <- sig$gene[sig$signature == "C7_like"]
want <- unique(c(sig6, sig7))
pm <- pmap[pmap$symbol %in% want & pmap$probe %in% expr[[1]], ]
cat("signature probes matched:", nrow(pm), "genes:", length(unique(pm$symbol)), "\n")
# collapse multiple probes per symbol by mean expression (matrix is already log2-transformed)
mat <- as.matrix(expr[, -1, drop=FALSE]); rownames(mat) <- expr[[1]]
mat <- mat[pm$probe, , drop=FALSE]
rs <- rowsum(mat, group=pm$symbol, reorder=FALSE)
cnt <- table(pm$symbol)
gene_mat <- rs / as.numeric(cnt[rownames(rs)])
z <- function(v) (v - mean(v, na.rm=TRUE)) / sd(v, na.rm=TRUE)
score_sig <- function(genes) {
  g <- intersect(genes, rownames(gene_mat))
  Z <- t(apply(gene_mat[g, , drop=FALSE], 1, z)); if (!is.matrix(Z)) Z <- matrix(Z, nrow=1)
  colMeans(Z, na.rm=TRUE)
}
clinical <- read.csv(file.path(DATA, "GSE44001_candidate_expression_clinical.csv"), check.names=FALSE)
sc <- data.frame(gsm=colnames(gene_mat), C6_score=score_sig(sig6), C7_score=score_sig(sig7), stringsAsFactors=FALSE)
sc$C6_minus_C7 <- sc$C6_score - sc$C7_score
m <- merge(clinical, sc, by="gsm", all=FALSE)
m$stage_high <- as.integer(m$Stage %in% c("IB2", "IIA"))
write.csv(m, file.path(OUT, "gse44001_state_scores_clinical.csv"), row.names=FALSE)
cat("GSE44001 merged:", nrow(m), "DFS events:", sum(m$dfs_event), "\n")
cat("signature genes used C6:", length(intersect(sig6, rownames(gene_mat))), "C7:", length(intersect(sig7, rownames(gene_mat))), "\n")

# 3. correlations with candidate expression
cor_rows <- list()
for (scol in c("C6_score","C7_score","C6_minus_C7")) for (v in c("ARPC1B","ITGB1","ACTR2")) {
  ok <- is.finite(m[[scol]]) & is.finite(m[[v]])
  ct <- suppressWarnings(cor.test(m[[scol]][ok], m[[v]][ok], method="spearman", exact=FALSE))
  cor_rows[[length(cor_rows)+1]] <- data.frame(score=scol, variable=v, n=sum(ok), spearman_rho=unname(ct$estimate), p=ct$p.value)
}
cor_df <- do.call(rbind, cor_rows); cor_df$bh_q <- p.adjust(cor_df$p, method="BH")
write.csv(cor_df, file.path(OUT, "gse44001_state_candidate_correlations.csv"), row.names=FALSE)
cat("\nGSE44001 candidate correlations:\n"); print(cor_df[order(cor_df$p), ], row.names=FALSE)

# 4. DFS Cox
cox_rows <- list()
for (scol in c("C6_score","C7_score","C6_minus_C7")) {
  d <- m[is.finite(m[[scol]]) & is.finite(m$dfs_months) & is.finite(m$dfs_event) & m$dfs_months > 0, ]
  d$score_z <- as.numeric(scale(d[[scol]]))
  fit <- coxph(Surv(dfs_months, dfs_event) ~ score_z, data=d); s <- summary(fit)
  cox_rows[[length(cox_rows)+1]] <- data.frame(score=scol, endpoint="DFS", model="univariable", n=nrow(d), events=sum(d$dfs_event),
    HR=s$conf.int[1,1], ci_low=s$conf.int[1,3], ci_high=s$conf.int[1,4], p=s$coefficients[1,5])
  # adjusted for binary stage (IB2/IIA vs IA2/IB1) and tumour diameter
  covs <- c("stage_high","diameter")
  if (all(covs %in% colnames(d))) {
    dd <- d[complete.cases(d[, c("dfs_months","dfs_event","score_z",covs)]), ]
    fit2 <- coxph(as.formula(sprintf("Surv(dfs_months, dfs_event) ~ score_z + %s", paste(covs, collapse=" + "))), data=dd)
    s2 <- summary(fit2)
    cox_rows[[length(cox_rows)+1]] <- data.frame(score=scol, endpoint="DFS", model="multivariable", n=nrow(dd), events=sum(dd$dfs_event),
      HR=s2$conf.int[1,1], ci_low=s2$conf.int[1,3], ci_high=s2$conf.int[1,4], p=s2$coefficients[1,5])
  }
}
cox_df <- do.call(rbind, cox_rows)
write.csv(cox_df, file.path(OUT, "gse44001_state_cox.csv"), row.names=FALSE)
cat("\nGSE44001 DFS Cox:\n"); print(cox_df, row.names=FALSE)
cat("\nDONE GSE44001 state signature analysis\n")