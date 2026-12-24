# 11_figures_ITGB1_evidence.R
# Integrated figures:
# Fig03: GEO bulk meta + TCGA forest + scRNA ITGB1 localization + MP_Score correlation
# Fig04: virtual perturbation top genes + pathway enrichment (CSCC; ADC exploratory panel)

project_dir <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮"
fig_dir <- file.path(project_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(scales)
})

col_dataset <- c(CSCC = "#D55E00", ADC = "#0072B2")
col_group <- c(Control = "#009E73", Tumor = "#D55E00")
theme_set(theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", size = 10),
        axis.text = element_text(colour = "black")))

save_plot <- function(p, name, width, height) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = width, height = height, device = "pdf")
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = width, height = height, dpi = 300)
  ggsave(file.path(fig_dir, paste0(name, ".tif")), p, width = width, height = height, dpi = 300,
         device = "tiff", compression = "lzw")
}

# ---------- Panel A: GEO bulk ITGB1 ----------
bulk <- read.csv(file.path(project_dir, "results", "GEO_bulk_limma_110MP_all.csv"))
bulk_itg <- bulk %>% filter(gene == "ITGB1")
meta <- read.csv(file.path(project_dir, "results", "GEO_CSCC_meta_110MP.csv")) %>% filter(gene == "ITGB1")
cat("Bulk ITGB1 rows:\n"); print(bulk_itg[, c("gse", "comparison", "logFC", "SE", "P.Value", "FDR_110")])
cat("Meta ITGB1:\n"); print(meta[, c("meta_logFC", "meta_SE", "meta_P", "FDR_meta", "datasets")])

bulk_plot <- bulk_itg %>%
  transmute(label = sprintf("%s\n(CSCC, n=%d vs %d)", gse, n_case, n_ctrl),
            logFC = logFC, lo = logFC - 1.96 * SE, hi = logFC + 1.96 * SE, type = "Cohort") %>%
  bind_rows(data.frame(
    label = "Meta-analysis\n(fixed effect)", logFC = meta$meta_logFC,
    lo = meta$meta_logFC - 1.96 * meta$meta_SE,
    hi = meta$meta_logFC + 1.96 * meta$meta_SE, type = "Meta"
  ))
bulk_plot$label <- factor(bulk_plot$label, levels = rev(unique(bulk_plot$label)))
pa <- ggplot(bulk_plot, aes(x = logFC, y = label, colour = type)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18, linewidth = 0.5) +
  geom_point(size = 2.2) +
  scale_colour_manual(values = c(Cohort = "#0072B2", Meta = "#D55E00")) +
  labs(x = "log2 fold change (tumor vs normal)", y = NULL,
       title = "A  GEO bulk CSCC (ITGB1 probe available)",
       subtitle = sprintf("Meta logFC=%.2f, P=%.2g, FDR=%.2g; GSE39001/GSE6473 platforms lack ITGB1",
                          meta$meta_logFC, meta$meta_P, meta$FDR_meta)) +
  theme(legend.position = "none", plot.subtitle = element_text(size = 7))

# ---------- Panel B: TCGA-CESC ITGB1 Cox forest ----------
cox <- read.csv(file.path(project_dir, "results", "TCGA_CESC_110MP_perSD_Cox.csv"))
cox_itg <- cox %>% filter(gene == "ITGB1") %>%
  mutate(histology = recode(histology, Squamous = "CSCC", Adeno = "ADC"),
         endpoint = factor(endpoint, levels = c("OS", "PFS", "DSS")),
         label = paste(histology, endpoint),
         sig = ifelse(FDR < 0.05, "FDR < 0.05", ifelse(FDR < 0.2, "FDR < 0.2", "FDR ≥ 0.2")))
cox_itg$label <- factor(cox_itg$label, levels = rev(c("CSCC OS", "CSCC PFS", "CSCC DSS", "ADC OS", "ADC PFS", "ADC DSS")))
cox_itg$txt <- sprintf("%.2f (%.2f–%.2f)\nP=%.3g, FDR=%.3g", cox_itg$HR_per_SD, cox_itg$CI_low, cox_itg$CI_high, cox_itg$P, cox_itg$FDR)
pb <- ggplot(cox_itg, aes(x = HR_per_SD, y = label, colour = histology, shape = endpoint)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.18, linewidth = 0.5) +
  geom_point(size = 2.4) +
  geom_text(aes(x = 2.42, label = txt), hjust = 0, size = 2.35, colour = "black", lineheight = 0.9) +
  scale_x_log10(breaks = c(0.75, 1, 1.5, 2), limits = c(0.7, 4.4)) +
  scale_colour_manual(values = col_dataset) +
  labs(x = "HR per 1 SD (log scale)", y = NULL, title = "B  TCGA-CESC ITGB1 survival (per-SD Cox)",
       shape = "Endpoint") +
  theme(legend.position = "bottom", legend.key.size = unit(0.3, "cm"))

# ---------- scRNA data ----------
rds <- list(
  CSCC = "E:/宫颈癌巨胞饮(Macropinocytosis)探究/scRNA_巨噬细胞巨胞饮/results/macrophages_SCC.rds",
  ADC  = "E:/宫颈癌巨胞饮(Macropinocytosis)探究/scRNA_巨噬细胞巨胞饮/results/macrophages_ADC.rds"
)
viol_list <- list(); scatter_list <- list(); stat_list <- list()
for (ds in names(rds)) {
  obj <- readRDS(rds[[ds]])
  expr <- as.numeric(GetAssayData(obj, layer = "data")["ITGB1", ])
  md <- obj@meta.data
  df <- data.frame(dataset = ds, Type = ifelse(md$Type == "Treat", "Tumor", "Control"),
                   ITGB1 = expr, MP_Score = md$MP_Score)
  viol_list[[ds]] <- df
  tumor_df <- df[df$Type == "Tumor", ]
  scatter_list[[ds]] <- tumor_df
  ct <- suppressWarnings(cor.test(tumor_df$ITGB1, tumor_df$MP_Score, method = "spearman"))
  stat_list[[ds]] <- data.frame(dataset = ds, rho = unname(ct$estimate), P = ct$p.value,
                                pct_tumor = mean(tumor_df$ITGB1 > 0) * 100,
                                pct_control = mean(df$ITGB1[df$Type == "Control"] > 0) * 100,
                                mean_tumor = mean(tumor_df$ITGB1),
                                mean_control = mean(df$ITGB1[df$Type == "Control"]))
  cat(ds, "scRNA ITGB1 stats:", round(stat_list[[ds]]$rho, 3), stat_list[[ds]]$P,
      "pct tumor/control:", round(stat_list[[ds]]$pct_tumor, 1), round(stat_list[[ds]]$pct_control, 1), "\n")
  rm(obj); gc()
}
viol_df <- bind_rows(viol_list)
viol_df$Type <- factor(viol_df$Type, levels = c("Control", "Tumor"))
pc <- ggplot(viol_df, aes(x = Type, y = ITGB1, fill = Type)) +
  geom_violin(trim = TRUE, linewidth = 0.25, scale = "width", alpha = 0.85) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.25) +
  facet_wrap(~ dataset, scales = "free_y") +
  scale_fill_manual(values = col_group) +
  labs(x = NULL, y = "ITGB1 expression (log-normalized)", title = "C  ITGB1 in macrophages (single cell)") +
  theme(legend.position = "none")

stat_df <- bind_rows(stat_list)
stat_df$label <- sprintf("rho=%.2f, P=%.1e", stat_df$rho, stat_df$P)
stat_df$label <- sub("e-0", "e-", stat_df$label)
scatter_df <- bind_rows(scatter_list)
set.seed(1)
scatter_df <- scatter_df %>% group_by(dataset) %>% slice_sample(prop = 1)
pd <- ggplot(scatter_df, aes(x = ITGB1, y = MP_Score)) +
  geom_point(colour = "#D55E00", alpha = 0.18, size = 0.35) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", linewidth = 0.45, se = FALSE) +
  geom_text(data = stat_df, aes(x = -Inf, y = Inf, label = label), hjust = -0.08, vjust = 1.2,
            inherit.aes = FALSE, size = 2.6) +
  facet_wrap(~ dataset, scales = "free_y") +
  labs(x = "ITGB1 expression (tumor macrophages)", y = "MP_Score",
       title = "D  ITGB1 correlates with macropinocytosis score in TAM") +
  theme(legend.position = "none")

fig03 <- (pa | pb) / (pc | pd) + plot_layout(heights = c(1, 1))
save_plot(fig03, "Fig03_ITGB1_multi_evidence", width = 12, height = 8.5)
write.csv(stat_df, file.path(project_dir, "results", "ITGB1_TAM_signature", "ITGB1_scRNA_MPscore_stats.csv"), row.names = FALSE)

# ---------- Fig04: virtual perturbation + pathway ----------
vp_cscc <- read.csv(file.path(project_dir, "results", "pathway_virtual_perturbation", "ITGB1_CSCC_KO_annotated.csv"))
vp_adc <- read.csv(file.path(project_dir, "results", "pathway_virtual_perturbation", "ITGB1_ADC_KO_annotated.csv"))

top20 <- vp_cscc %>% filter(p.adj < 0.05) %>% arrange(desc(Z)) %>% head(20) %>%
  mutate(gene = factor(gene, levels = rev(gene)),
         cor_cat = ifelse(is.na(cor_ITGB1), "NA", ifelse(cor_ITGB1 > 0, "positive", "negative")))
p4a <- ggplot(top20, aes(x = Z, y = gene, fill = cor_cat)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c(positive = "#D55E00", negative = "#0072B2", `NA` = "grey70"), na.value = "grey70") +
  labs(x = "Perturbation Z-score", y = NULL, fill = "ITGB1 cor",
       title = "A  CSCC: top 20 genes after ITGB1 virtual perturbation",
       subtitle = sprintf("%d significant genes (FDR<0.05); KO/OE overlap 63/63", sum(vp_cscc$p.adj < 0.05))) +
  theme(legend.position = "bottom", legend.key.size = unit(0.3, "cm"))

# selected pathway terms from CSCC fgsea
path_dir <- file.path(project_dir, "results", "pathway_virtual_perturbation")
sel_terms <- list(
  Hallmark = c("HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_COMPLEMENT",
               "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_ALLOGRAFT_REJECTION",
               "HALLMARK_MTORC1_SIGNALING", "HALLMARK_INFLAMMATORY_RESPONSE"),
  KEGG = c("KEGG_LYSOSOME", "KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION",
           "KEGG_SYSTEMIC_LUPUS_ERYTHEMATOSUS", "KEGG_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY"),
  GO_BP = c("GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION", "GOBP_REGULATION_OF_IMMUNE_RESPONSE",
            "GOBP_POSITIVE_REGULATION_OF_IMMUNE_SYSTEM_PROCESS", "GOBP_INFLAMMATORY_RESPONSE")
)
path_list <- list()
for (nm in names(sel_terms)) {
  f <- file.path(path_dir, paste0("ITGB1_CSCC_", nm, "_fgsea.csv"))
  x <- read.csv(f)
  x <- x %>% filter(pathway %in% sel_terms[[nm]]) %>% mutate(collection = nm)
  path_list[[nm]] <- x
}
path_df <- bind_rows(path_list) %>%
  mutate(pathway_clean = gsub("^HALLMARK_|^KEGG_|^GOBP_|_", " ", pathway),
         pathway_clean = trimws(pathway_clean),
         pathway_clean = paste0(collection, " | ", pathway_clean),
         pathway_clean = factor(pathway_clean, levels = rev(pathway_clean[order(NES)])))
p4b <- ggplot(path_df, aes(x = NES, y = pathway_clean, colour = collection, size = -log10(padj))) +
  geom_point() +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50", linewidth = 0.4) +
  scale_colour_manual(values = c(Hallmark = "#CC79A7", KEGG = "#0072B2", GO_BP = "#009E73")) +
  scale_size_continuous(range = c(2, 5), name = "-log10(FDR)") +
  labs(x = "Normalized enrichment score (fgsea)", y = NULL, colour = "Collection",
       title = "B  CSCC: ITGB1 perturbation pathways") +
  theme(legend.position = "right", legend.key.size = unit(0.3, "cm"))

top_adc <- vp_adc %>% arrange(desc(Z)) %>% head(15) %>%
  mutate(gene = factor(gene, levels = rev(gene)),
         sig = ifelse(p.adj < 0.05, "FDR<0.05", "FDR≥0.05"))
p4c <- ggplot(top_adc, aes(x = Z, y = gene, fill = sig)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c(`FDR<0.05` = "#D55E00", `FDR≥0.05` = "grey70")) +
  labs(x = "Perturbation Z-score", y = NULL, fill = NULL,
       title = "C  ADC: top 15 ranked genes (exploratory)",
       subtitle = sprintf("Only %d gene(s) FDR<0.05: %s",
                          sum(vp_adc$p.adj < 0.05),
                          paste(vp_adc$gene[vp_adc$p.adj < 0.05], collapse = ", "))) +
  theme(legend.position = "bottom", legend.key.size = unit(0.3, "cm"))

fig04 <- (p4a | p4b) / p4c + plot_layout(heights = c(1.15, 0.85))
save_plot(fig04, "Fig04_ITGB1_virtual_perturbation_pathway", width = 12, height = 8.5)
cat("Figures saved\n")