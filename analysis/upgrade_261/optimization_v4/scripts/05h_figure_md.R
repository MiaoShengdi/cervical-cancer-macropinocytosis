# 05h_figure_md.R: restyled FigV4_4 MD stability (color + line type + shape encoding)
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(patchwork); library(scales)
})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v4"
source(file.path(root, "scripts", "00_plot_style.R"), encoding = "UTF-8")
ts_path <- file.path(root, "05_drug_md", "tables", "table_MD_timeseries.csv")
outdir <- file.path(root, "05_drug_md", "figures"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
ts <- read.csv(ts_path, stringsAsFactors = FALSE)
labs <- c(JAK2_6VN8_baricitinib = "JAK2–baricitinib", JAK1_4P7E_filgotinib = "JAK1–filgotinib",
          JAK2_6VN8_filgotinib = "JAK2–filgotinib", JAK1_4P7E_baricitinib = "JAK1–baricitinib")
ts$complex_label <- factor(labs[ts$complex], levels = c("JAK2–baricitinib", "JAK1–filgotinib",
                                                         "JAK2–filgotinib", "JAK1–baricitinib"))
prod <- ts %>% filter(phase == "production")
if (nrow(prod) == 0) prod <- ts
prod$time_rel_ps <- prod$time_ps - 5.0

base_theme <- theme_pub(base_size = 8)
line_guides <- list(
  guides(colour = guide_legend(
           nrow = 2, byrow = TRUE, title = NULL,
           override.aes = list(
             linewidth = 0.55, size = 0.8,
             linetype = unname(lt_complex[c("JAK2–baricitinib", "JAK1–filgotinib",
                                            "JAK2–filgotinib", "JAK1–baricitinib")]),
             shape = unname(sh_complex[c("JAK2–baricitinib", "JAK1–filgotinib",
                                         "JAK2–filgotinib", "JAK1–baricitinib")])
           )))
)

pA <- ggplot(prod, aes(time_rel_ps, ligand_rmsd_A, colour = complex_label, linetype = complex_label)) +
  geom_hline(yintercept = 2, linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_line(linewidth = 0.5) +
  geom_point(aes(shape = complex_label), size = 0.55, alpha = 0.72, stroke = 0) +
  annotate("text", x = Inf, y = 2, label = "2 Å", hjust = 1.15, vjust = -0.35,
           size = 2.0, colour = "grey45") +
  scale_colour_manual(values = pal_complex, name = NULL) +
  scale_linetype_manual(values = lt_complex, name = NULL, guide = "none") +
  scale_shape_manual(values = sh_complex, name = NULL, guide = "none") +
  scale_x_continuous(breaks = pretty_breaks(5)) +
  labs(x = "Production time (ps)", y = "Ligand heavy-atom RMSD (Å)",
       title = "Ligand pose stability") + base_theme + line_guides

pB <- ggplot(prod, aes(time_rel_ps, protein_ca_rmsd_A, colour = complex_label, linetype = complex_label)) +
  geom_line(linewidth = 0.5) +
  scale_colour_manual(values = pal_complex, name = NULL) +
  scale_linetype_manual(values = lt_complex, name = NULL, guide = "none") +
  scale_x_continuous(breaks = pretty_breaks(5)) +
  labs(x = "Production time (ps)", y = "Protein Cα RMSD (Å)",
       title = "Protein backbone stability") + base_theme + line_guides

pC <- ggplot(prod, aes(time_rel_ps, ligand_contacts_4p5A, colour = complex_label, linetype = complex_label)) +
  geom_line(linewidth = 0.5) +
  scale_colour_manual(values = pal_complex, name = NULL) +
  scale_linetype_manual(values = lt_complex, name = NULL, guide = "none") +
  scale_x_continuous(breaks = pretty_breaks(5)) +
  labs(x = "Production time (ps)", y = "Contacting heavy atoms (≤4.5 Å)",
       title = "Ligand–protein contacts") + base_theme + line_guides

pD <- ggplot(prod, aes(complex_label, ligand_rmsd_A, fill = complex_label)) +
  geom_hline(yintercept = 2, linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_boxplot(width = 0.52, alpha = 0.32, outlier.shape = NA, linewidth = 0.35,
               colour = "grey20", show.legend = FALSE) +
  geom_jitter(aes(colour = complex_label), width = 0.11, size = 0.5, alpha = 0.5,
              stroke = 0, show.legend = FALSE) +
  scale_fill_manual(values = pal_complex, guide = "none") +
  scale_colour_manual(values = pal_complex, guide = "none") +
  labs(x = NULL, y = "Ligand heavy-atom RMSD (Å)",
       title = "Per-complex ligand RMSD distribution") +
  base_theme +
  theme(axis.text.x = element_text(angle = 22, hjust = 1, size = 6.9),
        legend.position = "none")

# Build a single shared legend (avoids duplicated collected guides)
leg <- cowplot::get_legend(pA + theme(legend.position = "bottom", legend.box.margin = margin(0, 0, 0, 0)))
rows <- (((pA + theme(legend.position = "none")) | (pB + theme(legend.position = "none"))) /
         ((pC + theme(legend.position = "none")) | pD)) +
  plot_layout(heights = c(0.64, 1.40), widths = c(1, 1.05)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 10))
fig <- wrap_elements(full = rows) / cowplot::ggdraw(leg) +
  plot_layout(heights = c(1, 0.085))
out <- file.path(outdir, "FigV4_4_MD_stability")
save_fig(fig, out, width = 8.8, height = 7.4, dpi = 300)
cat("saved", out, "\n")