# 04b_downstream_chain.R
# Build KO/OE robust downstream gene modules, score them in TCGA and macrophages,
# test survival associations and exploratory target->module->survival mediation.
# Usage: Rscript 04b_downstream_chain.R <SCC|ADC> <target> <tag>
suppressPackageStartupMessages({
  library(data.table)
  library(Seurat)
  library(Matrix)
  library(GSVA)
  library(survival)
  library(msigdbr)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 04b_downstream_chain.R <SCC|ADC> <target> <tag>")
ds <- args[1]; target <- args[2]; tag <- args[3]
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
proj <- file.path(root, "多组学整合_巨胞饮")
up <- file.path(proj, "upgrade_261")
res_vp <- file.path(up, "02_virtual_perturbation", "results")
out_dir <- file.path(up, "04_downstream_chain")
res_dir <- file.path(out_dir, "results"); dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
log_dir <- file.path(up, "logs")
sink(file.path(log_dir, paste0("04b_", ds, "_", target, "_", tag, ".log")), split = TRUE)
cat("=== Downstream chain:", ds, target, tag, " start:", as.character(Sys.time()), "===\n")

ko <- fread(file.path(res_vp, paste0(ds, "_", tag, "_", target, "_KO_full.csv")), data.table = FALSE)
oe <- fread(file.path(res_vp, paste0(ds, "_", tag, "_", target, "_OE_full.csv")), data.table = FALSE)
ko <- ko[ko$gene != target, c("gene", "distance", "Z", "FC", "p.value", "p.adj")]
oe <- oe[oe$gene != target, c("gene", "distance", "Z", "FC", "p.value", "p.adj")]
ko_sig_n <- sum(ko$p.adj < 0.05); oe_sig_n <- sum(oe$p.adj < 0.05)
colnames(ko)[-1] <- paste0("KO_", colnames(ko)[-1])
colnames(oe)[-1] <- paste0("OE_", colnames(oe)[-1])
m <- merge(ko, oe, by = "gene")
m$both_sig <- m$KO_p.adj < 0.05 & m$OE_p.adj < 0.05
m$robust_Z <- pmin(m$KO_Z, m$OE_Z)
cat("KO sig:", ko_sig_n, "; OE sig:", oe_sig_n,
    "; intersection:", sum(m$both_sig), "\n")

# Single-cell macrophage co-expression direction in Treat cells
rds <- file.path(root, "scRNA_巨噬细胞巨胞饮", "results", paste0("macrophages_", ds, ".rds"))
obj <- readRDS(rds)
dat <- GetAssayData(obj, assay = "RNA", layer = "data")
use_cells <- colnames(obj)[obj$Type == "Treat"]
xt <- as.numeric(dat[target, use_cells])
shared_genes <- m$gene[m$both_sig]
shared_genes <- intersect(shared_genes, rownames(dat))
cat("Shared genes tested in scTAM:", length(shared_genes), "\n")
co <- lapply(shared_genes, function(g) {
  xg <- as.numeric(dat[g, use_cells])
  if (sd(xg) == 0) return(c(NA, NA))
  ct <- suppressWarnings(cor.test(xg, xt, method = "spearman"))
  c(as.numeric(ct$estimate), ct$p.value)
})
co <- do.call(rbind, co)
co <- data.frame(gene = shared_genes, rho_target_scTAM = co[, 1], P_scTAM = co[, 2], stringsAsFactors = FALSE)
co$FDR_scTAM <- p.adjust(co$P_scTAM, "BH")
m <- merge(m, co, by = "gene", all.x = TRUE)
m$direction <- ifelse(!is.na(m$rho_target_scTAM) & m$rho_target_scTAM > 0, "positive",
                      ifelse(!is.na(m$rho_target_scTAM) & m$rho_target_scTAM < 0, "negative", "unknown"))
setorder(m, -robust_Z)
fwrite(m, file.path(res_dir, paste0("downstream_", ds, "_", target, "_genes.csv")))
cat("Direction counts among shared:\n"); print(table(m$direction[m$both_sig]))

mod_pos <- m$gene[m$both_sig & !is.na(m$rho_target_scTAM) & m$rho_target_scTAM > 0 & m$P_scTAM < 0.05]
mod_neg <- m$gene[m$both_sig & !is.na(m$rho_target_scTAM) & m$rho_target_scTAM < 0 & m$P_scTAM < 0.05]
if (length(mod_pos) < 5) mod_pos <- head(m$gene[m$both_sig & m$rho_target_scTAM > 0], 50)
if (length(mod_neg) < 5) mod_neg <- head(m$gene[m$both_sig & m$rho_target_scTAM < 0], 50)
cat("Module positive:", length(mod_pos), "; negative:", length(mod_neg), "\n")
mods <- list(module_pos = mod_pos, module_neg = mod_neg)
mods <- mods[lengths(mods) >= 5]
fwrite(data.frame(module = rep(names(mods), lengths(mods)), gene = unlist(mods, use.names = FALSE)),
       file.path(res_dir, paste0("modules_", ds, "_", target, ".csv")))

# scTAM module scores (all cells, genes z-scored across cells)
meta <- obj[[]]
cell_scores <- data.frame(cell = colnames(obj), Type = meta$Type, Sample = meta$Sample,
                          target_expr = as.numeric(dat[target, ]), MP_Score = meta$MP_Score)
for (nm in names(mods)) {
  gs <- intersect(mods[[nm]], rownames(dat))
  mat <- as.matrix(dat[gs, , drop = FALSE])
  z <- t(scale(t(mat)))
  cell_scores[[nm]] <- colMeans(z, na.rm = TRUE)
  wt <- suppressWarnings(wilcox.test(cell_scores[[nm]][cell_scores$Type == "Treat"],
                                     cell_scores[[nm]][cell_scores$Type == "Control"]))
  cat(sprintf("scTAM %s: Treat median %.3f vs Control %.3f, Wilcoxon P=%.2g\n", nm,
              median(cell_scores[[nm]][cell_scores$Type == "Treat"]),
              median(cell_scores[[nm]][cell_scores$Type == "Control"]), wt$p.value))
}
fwrite(cell_scores, file.path(res_dir, paste0("scTAM_", ds, "_", target, "_module_scores_cells.csv.gz")))
sc_sum <- list()
for (nm in names(mods)) {
  sc_sum[[nm]] <- data.frame(subtype = ds, target = target, module = nm, n_genes = length(mods[[nm]]),
                             median_Treat = median(cell_scores[[nm]][cell_scores$Type == "Treat"]),
                             median_Control = median(cell_scores[[nm]][cell_scores$Type == "Control"]),
                             wilcox_P = suppressWarnings(wilcox.test(cell_scores[[nm]][cell_scores$Type == "Treat"],
                                                                     cell_scores[[nm]][cell_scores$Type == "Control"])$p.value),
                             spearman_target = suppressWarnings(cor(cell_scores[[nm]], cell_scores$target_expr, method = "spearman")),
                             spearman_MPscore = suppressWarnings(cor(cell_scores[[nm]], cell_scores$MP_Score, method = "spearman")))
}
fwrite(do.call(rbind, sc_sum), file.path(res_dir, paste0("scTAM_", ds, "_", target, "_module_summary.csv")))
rm(obj, dat); gc()

# TCGA scores + survival/mediation
ex <- readRDS(file.path(out_dir, "data", "TCGA_CESC_expr_log2.rds"))
clin <- readRDS(file.path(out_dir, "data", "TCGA_CESC_clinical.rds"))
ss_existing <- fread(file.path(res_dir, "TCGA_CESC_ssGSEA_scores.csv"), data.table = FALSE)
h <- ifelse(ds == "SCC", "Squamous", "Adeno")
clin_h <- clin[clin$histology == h, , drop = FALSE]
sam <- intersect(clin_h$sampleId, colnames(ex))
cat("TCGA", ds, "samples:", length(sam), "\n")
mp_genes <- unique(toupper(trimws(readLines(file.path(root, "巨胞饮相关基因列表.txt"), warn = FALSE))))
mp_genes <- intersect(mp_genes, rownames(ex))
sets <- c(mods, list(MP_Score = mp_genes))
sets <- lapply(sets, function(g) intersect(g, rownames(ex)))
sets <- sets[lengths(sets) >= 5]
param <- ssgseaParam(exprData = ex[, sam, drop = FALSE], geneSets = sets, minSize = 5, maxSize = 5000, normalize = TRUE)
ss <- gsva(param, verbose = FALSE)
ss_df <- data.frame(sampleId = colnames(ss), t(ss), check.names = FALSE)
fwrite(ss_df, file.path(res_dir, paste0("TCGA_", ds, "_", target, "_module_ssGSEA.csv")))

# merge target expression
tx <- data.frame(sampleId = sam, target_expr = as.numeric(ex[target, sam]))
d <- merge(clin_h, ss_df, by = "sampleId"); d <- merge(d, tx, by = "sampleId")
# correlation module vs target and immune scores
cor_rows <- list()
for (nm in c(names(mods), "MP_Score")) {
  if (!nm %in% colnames(d)) next
  ct <- suppressWarnings(cor.test(d[[nm]], d$target_expr, method = "spearman"))
  cor_rows[[nm]] <- data.frame(subtype = ds, target = target, score = nm, n = nrow(d),
                               spearman_rho = as.numeric(ct$estimate), P = ct$p.value)
}
fwrite(do.call(rbind, cor_rows), file.path(res_dir, paste0("TCGA_", ds, "_", target, "_module_target_cor.csv")))

# immune correlations
ss_old <- ss_existing
colnames(ss_old)[-1] <- paste0("immune_", colnames(ss_old)[-1])
di <- merge(ss_df, ss_old, by = "sampleId")
imm_cols <- grep("^immune_", colnames(di), value = TRUE)
imm_rows <- list()
for (nm in c(names(mods), "MP_Score")) {
  if (!nm %in% colnames(di)) next
  for (ic in imm_cols) {
    ct <- suppressWarnings(cor.test(di[[nm]], di[[ic]], method = "spearman"))
    imm_rows[[paste(nm, ic)]] <- data.frame(subtype = ds, score = nm, immune_score = sub("^immune_", "", ic), n = nrow(di),
                                            spearman_rho = as.numeric(ct$estimate), P = ct$p.value)
  }
}
imm_df <- do.call(rbind, imm_rows); imm_df$FDR <- p.adjust(imm_df$P, "BH")
fwrite(imm_df, file.path(res_dir, paste0("TCGA_", ds, "_", target, "_module_immune_cor.csv")))

# survival univariate
endpoints <- list(OS = c("OS_time", "OS_event"), PFS = c("PFS_time", "PFS_event"), DSS = c("DSS_time", "DSS_event"))
cox_rows <- list(); joint_rows <- list(); med_rows <- list()
for (ep in names(endpoints)) {
  tc <- endpoints[[ep]][1]; ec <- endpoints[[ep]][2]
  for (nm in c("target_expr", names(mods), "MP_Score")) {
    if (!nm %in% colnames(d)) next
    dd <- d[, c(tc, ec, nm)]; dd <- dd[complete.cases(dd), ]; dd <- dd[dd[[tc]] > 0 & is.finite(dd[[nm]]), ]
    if (nrow(dd) < 10 || sum(dd[[ec]]) < 3 || sd(dd[[nm]]) == 0) next
    dd$z <- as.numeric(scale(dd[[nm]]))
    fit <- tryCatch(coxph(Surv(dd[[tc]], dd[[ec]]) ~ z, data = dd), error = function(e) NULL)
    if (is.null(fit)) next
    s <- summary(fit); co <- s$coefficients[1, ]; ci <- s$conf.int[1, ]
    cox_rows[[paste(ep, nm)]] <- data.frame(subtype = ds, target = target, endpoint = ep, score = nm,
                                            n = nrow(dd), events = sum(dd[[ec]]), HR_per_SD = as.numeric(co["exp(coef)"]),
                                            CI_low = as.numeric(ci["lower .95"]), CI_high = as.numeric(ci["upper .95"]),
                                            P = as.numeric(co["Pr(>|z|)"]))
  }
  # joint OS target + module
  for (nm in names(mods)) {
    if (!nm %in% colnames(d)) next
    dd <- d[, c(tc, ec, "target_expr", nm)]; dd <- dd[complete.cases(dd), ]
    dd <- dd[dd[[tc]] > 0 & is.finite(dd$target_expr) & is.finite(dd[[nm]]), ]
    if (nrow(dd) < 15 || sum(dd[[ec]]) < 5) next
    dd$z_target <- as.numeric(scale(dd$target_expr)); dd$z_module <- as.numeric(scale(dd[[nm]]))
    fit <- tryCatch(coxph(Surv(dd[[tc]], dd[[ec]]) ~ z_target + z_module, data = dd), error = function(e) NULL)
    if (is.null(fit)) next
    s <- summary(fit)
    for (term in rownames(s$coefficients)) {
      co <- s$coefficients[term, ]; ci <- s$conf.int[term, ]
      joint_rows[[paste(ep, nm, term)]] <- data.frame(subtype = ds, target = target, endpoint = ep, module = nm,
                                                      term = term, n = nrow(dd), events = sum(dd[[ec]]),
                                                      HR = as.numeric(co["exp(coef)"]), CI_low = as.numeric(ci["lower .95"]),
                                                      CI_high = as.numeric(ci["upper .95"]), P = as.numeric(co["Pr(>|z|)"]))
    }
    # mediation (product-of-coefficients, bootstrap)
    if (ep == "OS" || ep == "PFS" || ep == "DSS") {
      set.seed(2026)
      B <- 500
      run_med <- function(dat) {
        dat$t <- as.numeric(scale(dat$target_expr)); dat$m <- as.numeric(scale(dat[[nm]]))
        ft <- tryCatch(coxph(Surv(dat[[tc]], dat[[ec]]) ~ t, data = dat), error = function(e) NULL)
        fm <- tryCatch(lm(m ~ t, data = dat), error = function(e) NULL)
        fo <- tryCatch(coxph(Surv(dat[[tc]], dat[[ec]]) ~ t + m, data = dat), error = function(e) NULL)
        if (is.null(ft) || is.null(fm) || is.null(fo)) return(c(NA, NA, NA, NA))
        bt <- unname(coef(ft)["t"]); a <- unname(coef(fm)["t"]); bo <- coef(fo)
        c(total = bt, a = a, b = unname(bo["m"]), indirect = unname(a * bo["m"]))
      }
      base <- run_med(dd)
      boot <- replicate(B, { idx <- sample(nrow(dd), replace = TRUE); tryCatch(run_med(dd[idx, ]), error = function(e) c(total = NA, a = NA, b = NA, indirect = NA)) })
      if (is.null(dim(boot))) boot <- matrix(boot, nrow = 4)
      rownames(boot) <- c("total", "a", "b", "indirect")
      boot <- boot[, colSums(is.na(boot)) == 0, drop = FALSE]
      tot <- as.numeric(base["total"]); ind <- as.numeric(base["indirect"])
      if (ncol(boot) > 10) {
        ci_lo <- as.numeric(quantile(boot["indirect", ], 0.025))
        ci_hi <- as.numeric(quantile(boot["indirect", ], 0.975))
        bp <- min(1, 2 * min(mean(boot["indirect", ] <= 0), mean(boot["indirect", ] >= 0)))
      } else { ci_lo <- NA; ci_hi <- NA; bp <- NA }
      med_rows[[paste(ep, nm)]] <- data.frame(subtype = ds, target = target, endpoint = ep, module = nm,
                                              n = nrow(dd), events = sum(dd[[ec]]), total_effect = tot,
                                              a_target_to_module = as.numeric(base["a"]),
                                              b_module_to_surv = as.numeric(base["b"]),
                                              indirect_effect = ind,
                                              prop_mediated = ifelse(!is.na(tot) && tot != 0, ind / tot, NA),
                                              boot_CI_low = ci_lo, boot_CI_high = ci_hi, boot_P = bp,
                                              n_boot_ok = ncol(boot))
    }
  }
}
cox_df <- do.call(rbind, cox_rows)
if (!is.null(cox_df)) { cox_df$FDR <- p.adjust(cox_df$P, "BH"); fwrite(cox_df, file.path(res_dir, paste0("TCGA_", ds, "_", target, "_module_cox.csv"))) }
joint_df <- do.call(rbind, joint_rows); if (!is.null(joint_df)) { joint_df$FDR <- p.adjust(joint_df$P, "BH"); fwrite(joint_df, file.path(res_dir, paste0("TCGA_", ds, "_", target, "_cox_joint.csv"))) }
med_df <- do.call(rbind, med_rows); if (!is.null(med_df)) fwrite(med_df, file.path(res_dir, paste0("TCGA_", ds, "_", target, "_mediation.csv")))
cat("Cox results:\n"); if (!is.null(cox_df)) print(cox_df[cox_df$endpoint == "OS", ])
cat("Mediation results:\n"); if (!is.null(med_df)) print(med_df)
cat("=== Done:", as.character(Sys.time()), "===\n")
sink()