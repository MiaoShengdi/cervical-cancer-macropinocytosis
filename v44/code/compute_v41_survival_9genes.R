suppressPackageStartupMessages(library(survival))
base <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
st <- file.path(base, "08_manuscript/v41_high_density/source_tables")
e <- readRDS(file.path(base, "04_downstream_chain/data/TCGA_CESC_expr_log2.rds"))
cl <- readRDS(file.path(base, "04_downstream_chain/data/TCGA_CESC_clinical.rds"))
genes <- c("GSK3B","ARPC1B","PIK3CA","ITGB1","SLC38A7","ARPC5","PARD6B","CTNNB1","DHODH","ACTR2")
cat("clinical n:", nrow(cl), "events OS:", sum(cl$OS_event), "DSS:", sum(cl$DSS_event), "\n")
print(table(cl$histology))
rows <- list()
for (h in c("Squamous","Adeno")) {
  d <- cl[cl$histology == h, ]
  d <- d[paste0(d$sampleId, "-01") %in% colnames(e) | d$sampleId %in% colnames(e), ]
  sam <- ifelse(d$sampleId %in% colnames(e), d$sampleId, paste0(d$sampleId, "-01"))
  d <- d[sam %in% colnames(e), ]; sam <- sam[sam %in% colnames(e)]
  for (ep in c("OS")) {
    tt <- paste0(ep, "_time"); ee <- paste0(ep, "_event")
    for (g in genes) {
      if (!g %in% rownames(e)) next
      x <- as.numeric(e[g, sam]); z <- as.numeric(scale(x))
      dd <- data.frame(time=d[[tt]], event=d[[ee]], z=z)
      dd <- dd[complete.cases(dd) & is.finite(dd$z) & dd$time >= 0, ]
      fit <- coxph(Surv(time, event) ~ z, data=dd)
      s <- summary(fit)
      rows[[length(rows)+1]] <- data.frame(cohort=paste0("TCGA-CESC ", ifelse(h=="Squamous","CSCC","ADC")),
        endpoint=ep, gene=g, n=nrow(dd), events=sum(dd$event),
        HR=s$conf.int[1,"exp(coef)"], CI_low=s$conf.int[1,"lower .95"], CI_high=s$conf.int[1,"upper .95"],
        P=s$coefficients[1,"Pr(>|z|)"], stringsAsFactors=FALSE)
    }
  }
}
tc <- do.call(rbind, rows)
write.csv(tc, file.path(st, "v41_tcga_survival_9genes.csv"), row.names=FALSE)
cat("\nTCGA results:\n")
print(tc[tc$endpoint=="OS", ], row.names=FALSE, digits=4)

# GSE44001 external DFS
g <- read.csv(file.path(st, "v41_gse44001_9genes_clinical.csv"), check.names=FALSE)
g$stage_high <- as.integer(g$Stage %in% c("IB2","IIA"))
gr <- list()
for (gname in genes) {
  if (!gname %in% colnames(g)) next
  g$z <- as.numeric(scale(g[[gname]]))
  f1 <- coxph(Surv(dfs_months, dfs_event) ~ z, data=g)
  s1 <- summary(f1)
  f2 <- coxph(Surv(dfs_months, dfs_event) ~ z + diameter + stage_high, data=g)
  s2 <- summary(f2)
  gr[[length(gr)+1]] <- data.frame(cohort="GSE44001 (early CSCC)", gene=gname, n=nrow(g), events=sum(g$dfs_event),
    HR_uni=s1$conf.int[1,"exp(coef)"], CI_low_uni=s1$conf.int[1,"lower .95"], CI_high_uni=s1$conf.int[1,"upper .95"], P_uni=s1$coefficients[1,"Pr(>|z|)"],
    HR_adj=s2$conf.int["z","exp(coef)"], CI_low_adj=s2$conf.int["z","lower .95"], CI_high_adj=s2$conf.int["z","upper .95"], P_adj=s2$coefficients["z","Pr(>|z|)"], stringsAsFactors=FALSE)
}
gg <- do.call(rbind, gr)
write.csv(gg, file.path(st, "v41_gse44001_dfs_9genes.csv"), row.names=FALSE)
cat("\nGSE44001 results:\n")
print(gg, row.names=FALSE, digits=4)
cat("\nDONE\n")