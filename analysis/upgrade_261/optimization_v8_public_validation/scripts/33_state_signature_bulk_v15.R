# Derive C6_like and C7_like malignant-state signatures from the independent CSCC section
# and test them in TCGA-CESC (expression, TME context and survival; v15 exploratory).
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(survival)})
BASE <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
V8 <- file.path(BASE, "optimization_v8_public_validation")
IND <- file.path(V8, "results/spatial_independent_validation")
OUT <- file.path(V8, "results/state_signature_validation")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
obj <- readRDS(file.path(V8, "data/independent_spatial/scidb11624/spatial.rds"))
counts <- as(LayerData(obj, assay="RNA", layer="counts"), "dgCMatrix")
meta <- obj@meta.data
grp <- as.character(meta$SpotType2)
keep <- grp %in% c("C6_like", "C7_like")
counts <- counts[, keep]
grp <- factor(grp[keep], levels=c("C6_like", "C7_like"))
cat("C6/C7 spots:", sum(grp=="C6_like"), sum(grp=="C7_like"), "\n")
lib <- colSums(counts)
mm <- model.matrix(~ 0 + grp); colnames(mm) <- levels(grp)
pb <- as.matrix(counts %*% mm)
logcpm <- log1p(t(t(pb) / as.numeric(lib %*% mm)) * 1e6)
diff <- logcpm[, "C6_like"] - logcpm[, "C7_like"]
detC6 <- Matrix::rowMeans(counts[, grp == "C6_like", drop=FALSE] > 0)
detC7 <- Matrix::rowMeans(counts[, grp == "C7_like", drop=FALSE] > 0)
tcga <- readRDS(file.path(BASE, "04_downstream_chain/data/TCGA_CESC_expr_log2.rds"))
valid <- rownames(counts) %in% rownames(tcga) &
  pmax(logcpm[, "C6_like"], logcpm[, "C7_like"]) > 1.5 &
  pmax(detC6, detC7) > 0.20 &
  abs(diff) > 0.50 &
  !grepl("^(RP[LS]|MT-|HB[AD]|IG[HLK]|MALAT1|NEAT1)", rownames(counts))
cat("valid signature candidates:", sum(valid), "\n")
d <- data.frame(gene=rownames(counts), logCPM_C6=logcpm[, "C6_like"], logCPM_C7=logcpm[, "C7_like"],
                diff=diff, detection_C6=detC6, detection_C7=detC7, valid=valid, stringsAsFactors=FALSE)
d <- d[d$valid, ]
sig6 <- head(d[order(-d$diff), ], 100); sig6$signature <- "C6_like"
sig7 <- head(d[order(d$diff), ], 100); sig7$signature <- "C7_like"
sig <- rbind(sig6, sig7); sig$rank <- ave(-abs(sig$diff), sig$signature, FUN=seq_along)
write.csv(sig, file.path(OUT, "state_signature_top_genes.csv"), row.names=FALSE)
cat("signature genes:", nrow(sig), "C6 in TCGA:", sum(sig6$gene %in% rownames(tcga)),
    "C7 in TCGA:", sum(sig7$gene %in% rownames(tcga)), "\n")

# score TCGA samples (z-score each gene across all 308 samples)
z <- function(v) (v - mean(v, na.rm=TRUE)) / sd(v, na.rm=TRUE)
score_sig <- function(genes) {
  g <- intersect(genes, rownames(tcga))
  Z <- t(apply(tcga[g, , drop=FALSE], 1, z))
  if (!is.matrix(Z)) Z <- matrix(Z, nrow=1)
  colMeans(Z, na.rm=TRUE)
}
sc <- data.frame(sample15=colnames(tcga),
                 C6_score=score_sig(sig6$gene),
                 C7_score=score_sig(sig7$gene),
                 stringsAsFactors=FALSE)
sc$C6_minus_C7 <- sc$C6_score - sc$C7_score
cl <- read.csv(file.path(V8, "results/survival_robustness/TCGA_CESC_survival_merged_v8.csv"), check.names=FALSE)
m <- merge(cl, sc, by.x="sampleId", by.y="sample15", all=FALSE)
write.csv(m, file.path(OUT, "tcga_state_clinical_merged.csv"), row.names=FALSE)
cat("merged clinical+score:", nrow(m), "CSCC:", sum(m$hist=="CSCC"), "ADC:", sum(m$hist=="ADC"), "\n")

# correlations in CSCC
vars <- c("TME_Macrophage","TME_CAF","TME_Endothelial","TME_Tcell","TME_Cytotoxic","ITGB1_z","ARPC1B_z","ACTR2_z")
cs <- m[m$hist=="CSCC", ]
cor_rows <- list()
for (scol in c("C6_score","C7_score","C6_minus_C7")) for (v in vars) {
  ok <- is.finite(cs[[scol]]) & is.finite(cs[[v]])
  ct <- suppressWarnings(cor.test(cs[[scol]][ok], cs[[v]][ok], method="spearman", exact=FALSE))
  cor_rows[[length(cor_rows)+1]] <- data.frame(score=scol, variable=v, n=sum(ok),
    spearman_rho=unname(ct$estimate), p=ct$p.value)
}
cor_df <- do.call(rbind, cor_rows); cor_df$bh_q <- p.adjust(cor_df$p, method="BH")
write.csv(cor_df, file.path(OUT, "tcga_state_correlations.csv"), row.names=FALSE)
cat("\nTop CSCC correlations:\n"); print(cor_df[order(cor_df$p), ][1:12, ], row.names=FALSE)

# histology difference
hist_rows <- list()
for (scol in c("C6_score","C7_score","C6_minus_C7")) {
  x <- m[[scol]][m$hist=="CSCC"]; y <- m[[scol]][m$hist=="ADC"]
  wt <- wilcox.test(x, y, exact=FALSE)
  hist_rows[[length(hist_rows)+1]] <- data.frame(score=scol, n_CSCC=length(x), n_ADC=length(y),
    mean_CSCC=mean(x), mean_ADC=mean(y), wilcox_p=wt$p.value)
}
hist_df <- do.call(rbind, hist_rows)
write.csv(hist_df, file.path(OUT, "tcga_state_histology.csv"), row.names=FALSE)
cat("\nHistology:\n"); print(hist_df, row.names=FALSE)

# survival Cox (CSCC; univariable and multivariable)
endpoints <- list(OS=c("OS_time","OS_event"), DSS=c("DSS_time","DSS_event"),
                  PFS=c("PFS_time","PFS_event"), DFS=c("DFS_time","DFS_event"))
cox_rows <- list()
for (scol in c("C6_score","C7_score","C6_minus_C7")) {
  for (ep in names(endpoints)) {
    tt <- endpoints[[ep]][1]; ee <- endpoints[[ep]][2]
    dsub <- cs[is.finite(cs[[scol]]) & is.finite(cs[[tt]]) & is.finite(cs[[ee]]) & cs[[tt]] > 0, ]
    if (nrow(dsub) < 20 || sum(dsub[[ee]]) < 5) next
    dsub$score_z <- as.numeric(scale(dsub[[scol]]))
    fit <- coxph(as.formula(sprintf("Surv(%s, %s) ~ score_z", tt, ee)), data=dsub)
    s <- summary(fit)
    cox_rows[[length(cox_rows)+1]] <- data.frame(score=scol, endpoint=ep, model="univariable",
      n=nrow(dsub), events=sum(dsub[[ee]]), HR=s$conf.int[1,1], ci_low=s$conf.int[1,3],
      ci_high=s$conf.int[1,4], p=s$coefficients[1,5])
    covars <- c("age","stage_adv","grade_high_bin")
    if (all(covars %in% colnames(dsub))) {
      dd <- dsub[complete.cases(dsub[, c(tt,ee,"score_z",covars)]), ]
      if (nrow(dd) >= 30 && sum(dd[[ee]]) >= 8) {
        fit2 <- coxph(as.formula(sprintf("Surv(%s, %s) ~ score_z + age + stage_adv + grade_high_bin", tt, ee)), data=dd)
        s2 <- summary(fit2)
        cox_rows[[length(cox_rows)+1]] <- data.frame(score=scol, endpoint=ep, model="multivariable",
          n=nrow(dd), events=sum(dd[[ee]]), HR=s2$conf.int[1,1], ci_low=s2$conf.int[1,3],
          ci_high=s2$conf.int[1,4], p=s2$coefficients[1,5])
      }
    }
  }
}
cox_df <- do.call(rbind, cox_rows)
write.csv(cox_df, file.path(OUT, "tcga_state_cox.csv"), row.names=FALSE)
cat("\nCox:\n"); print(cox_df, row.names=FALSE)
cat("\nDONE state signature TCGA analysis\n")