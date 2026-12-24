# 04b_figure_docking_depmap.R: restyled FigV4_3 docking, redocking and DepMap
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork); library(scales)
})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v4"
source(file.path(root, "scripts", "00_plot_style.R"), encoding = "UTF-8")
outdir <- file.path(root, "04_external_validation", "figures"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dockdir <- file.path(root, "05_drug_md")

# ---------- data ----------
dock <- read.csv(file.path(dockdir, "docking_results", "docking_scores.csv"), stringsAsFactors = FALSE)
dock$receptor_lab <- ifelse(dock$receptor == "JAK2_6VN8", "JAK2 (6VN8)", "JAK1 (4P7E)")
dock$ligand <- factor(dock$ligand, levels = c("baricitinib", "filgotinib", "AZD1480"))
dock$receptor_lab <- factor(dock$receptor_lab, levels = c("JAK2 (6VN8)", "JAK1 (4P7E)"))
dock$lab_col <- ifelse(dock$best_affinity_kcal_mol < -9.5, "light", "dark")

rmsd <- read.csv(file.path(dockdir, "tables", "redocking_rmsd.csv"), stringsAsFactors = FALSE)
rmsd$label <- ifelse(rmsd$receptor == "JAK2_6VN8", "JAK2\nbaricitinib", "JAK1\nfilgotinib")
rmsd$label <- factor(rmsd$label, levels = c("JAK2\nbaricitinib", "JAK1\nfilgotinib"))
rmsd_sum <- rmsd %>% group_by(receptor, label) %>%
  summarise(top_pose = rmsd_to_crystal_A[mode == 1], best_top5 = min(rmsd_to_crystal_A[mode <= 5]), .groups = "drop")

dep <- read.csv(file.path(root, "04_external_validation", "tables", "table_DepMap_cervical_gene_effect_long.csv"), stringsAsFactors = FALSE)
core <- c("ITGB1", "ARPC1B", "ACTR2", "JAK1", "JAK2")
dep_core <- dep %>% filter(gene %in% core)
dep_core$gene <- factor(dep_core$gene, levels = core)
summ <- read.csv(file.path(root, "04_external_validation", "tables", "table_DepMap_cervical_gene_summary.csv"), stringsAsFactors = FALSE)
summ_core <- summ %>% filter(gene %in% core)
pal <- pal_genes5

# ---- A: docking affinity heatmap (sequential blues: darker = stronger binding) ----
pA <- ggplot(dock, aes(x = receptor_lab, y = ligand, fill = best_affinity_kcal_mol)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.2f", best_affinity_kcal_mol), colour = lab_col), size = 2.8) +
  scale_fill_gradientn(colours = rev(seq_blue), name = "Best affinity\n(kcal/mol)") +
  scale_colour_manual(values = c(dark = "grey10", light = "white"), guide = "none") +
  labs(x = NULL, y = NULL, title = "Kinase-domain docking") +
  theme_pub(base_size = 8, legend_position = "right") +
  theme(axis.text.x = element_text(size = 7.2), axis.text.y = element_text(size = 7.2)) +
  guides(fill = guide_colourbar(barheight = unit(1.3, "cm"), barwidth = unit(0.22, "cm"), title.vjust = 0.8))

# ---- B: redocking pose reproduction (dumbbell rather than bar chart) ----
pB <- ggplot(rmsd_sum, aes(y = label)) +
  geom_vline(xintercept = 2, linetype = "dashed", colour = "grey50", linewidth = 0.35) +
  geom_segment(aes(x = best_top5, xend = top_pose, y = label, yend = label),
               colour = "grey65", linewidth = 0.45) +
  geom_point(aes(x = top_pose, colour = "Top pose"), size = 2.1, stroke = 0) +
  geom_point(aes(x = best_top5, colour = "Best of top 5"), size = 1.9, shape = 23,
             fill = "white", stroke = 0.75) +
  geom_text(aes(x = top_pose, label = sprintf("%.2f Å", top_pose)), hjust = -0.22,
            size = 2.15, colour = "grey15") +
  geom_text(aes(x = best_top5, label = sprintf("best %.2f", best_top5)), hjust = 1.18,
            size = 2.0, colour = "grey35") +
  annotate("text", x = 2, y = 2.26, label = "2.0 Å", hjust = -0.10, vjust = 0,
           size = 2.0, colour = "grey45") +
  scale_colour_manual(values = c(`Top pose` = "#0072B2", `Best of top 5` = "grey25"), name = NULL) +
  scale_x_continuous(limits = c(0, 3.05), breaks = seq(0, 3, 1),
                     expand = expansion(mult = c(0.02, 0.03))) +
  scale_y_discrete(expand = expansion(add = c(0.35, 0.35))) +
  labs(x = "RMSD to crystal ligand (Å)", y = NULL, title = "Redocking pose reproduction") +
  theme_pub(base_size = 8) +
  theme(axis.text.y = element_text(size = 7.0, lineheight = 0.9),
        legend.position = "bottom", legend.margin = margin(t = -2))

# ---- C: DepMap dependency (horizontal flat boxes + jitter) ----
dep_core$gene_y <- factor(dep_core$gene, levels = rev(core))
pC <- ggplot(dep_core, aes(x = gene_effect, y = gene_y)) +
  geom_vline(xintercept = c(-0.5, -1), linetype = c("dotted", "dashed"),
             colour = "grey65", linewidth = 0.32) +
  geom_boxplot(aes(fill = gene_y), width = 0.52, outlier.shape = NA, alpha = 0.18,
               colour = "grey20", linewidth = 0.35, show.legend = FALSE) +
  geom_jitter(aes(colour = gene_y), height = 0.12, width = 0, size = 0.65, alpha = 0.62,
              stroke = 0, show.legend = FALSE) +
  scale_fill_manual(values = pal) + scale_colour_manual(values = pal) +
  scale_x_continuous(limits = c(-1.85, 0.5), breaks = seq(-1.5, 0.5, 0.5)) +
  labs(x = "CRISPR gene effect (DepMap)", y = NULL,
       title = "Cervical cancer cell-line dependency") +
  theme_pub(base_size = 8) +
  theme(axis.text.y = element_text(size = 7.2))

# ---- D: per-model dependency heatmap (facet strips but no grey blocks) ----
hm <- dep_core %>%
  mutate(histology_group = factor(histology_group,
                                  levels = c("Squamous (CESC)", "Adenocarcinoma (ECAD/CEAD)", "Other cervical")))
ord <- hm %>% filter(gene == "ACTR2") %>% arrange(histology_group, gene_effect) %>% pull(CellLineName)
hm$CellLineName <- factor(hm$CellLineName, levels = ord)
pD <- ggplot(hm, aes(x = gene, y = CellLineName, fill = gene_effect)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2f", gene_effect)), size = 1.75, colour = "grey10") +
  facet_grid(histology_group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(low = div_low, mid = div_mid, high = div_high, midpoint = 0,
                       limits = c(-1.6, 0.4), name = "Gene effect") +
  labs(x = NULL, y = NULL, title = "Per-model dependency profile") +
  theme_pub(base_size = 8, legend_position = "right") +
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        strip.text.y.left = element_text(angle = 90, face = "plain", size = 6.3,
                                         hjust = 0.5, lineheight = 1.0, margin = margin(r = 2)),
        panel.spacing.y = unit(2.5, "pt"),
        axis.text.y = element_text(size = 6.1),
        axis.text.x = element_text(size = 7.4),
        plot.margin = margin(4, 5, 3, 8)) +
  guides(fill = guide_colourbar(barheight = unit(1.45, "cm"), barwidth = unit(0.22, "cm"),
                                title.vjust = 0.8))

fig <- ((pA | pB) / (pC | pD)) +
  plot_layout(heights = c(0.64, 1.40), widths = c(1, 1.05)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 10))
out <- file.path(outdir, "FigV4_3_docking_DepMap")
save_fig(fig, out, width = 8.9, height = 8.8, dpi = 300)
cat("saved", out, "\n")