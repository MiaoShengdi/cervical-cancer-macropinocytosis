# 08_figure_MP110_and_integration.R
# Figure V5-4: 110 macropinocytosis genes in 1 Mb A/B compartments and
# overlap with published Ncepi vs Carcinoma* differential compartment tables.
# Also builds integration summary tables for the Hi-C report.

setwd("E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v5_hic")
source("scripts/00_plot_style.R")
source("scripts/01_hic_common.R")
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})
dir.create("06_integration/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("06_integration/tables", recursive = TRUE, showWarnings = FALSE)

mp <- fread("02_compartment/MP110_compartment_1Mb.csv")
mpf <- mp[is.finite(mean_delta_vs_Ncepi)]
setorder(mpf, mean_delta_vs_Ncepi)
mpf[, rank := .I]
mpf[, group := fifelse(gene %in% c("ITGB1", "ARPC1B", "ACTR2"), gene, "Other MP genes")]
mpf[, group := factor(group, levels = c("ITGB1", "ARPC1B", "ACTR2", "Other MP genes"))]
lab_dt <- mpf[gene %in% c("ITGB1", "ARPC1B", "ACTR2") |
                abs(mean_delta_vs_Ncepi) >= 0.018]

p_a <- ggplot(mpf, aes(x = rank, y = mean_delta_vs_Ncepi)) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.3, linetype = "dashed") +
  geom_point(aes(colour = group), size = 1.7, alpha = 0.9) +
  geom_text_repel(data = lab_dt, aes(label = gene), size = 2.1,
                  min.segment.length = 0, segment.size = 0.25,
                  box.padding = 0.35, point.padding = 0.2, max.overlaps = Inf,
                  seed = 7) +
  scale_colour_manual(values = c(ITGB1 = "#0072B2", ARPC1B = "#D55E00",
                                 ACTR2 = "#009E73", `Other MP genes` = "grey70"),
                      breaks = c("ITGB1", "ARPC1B", "ACTR2"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 100, 20), expand = expansion(mult = c(0.02, 0.04))) +
  labs(x = "110 macropinocytosis genes (ranked by mean PC1 difference)",
       y = "Mean PC1 difference (Carcinoma \u2212 Ncepi)",
       title = "MP genes remain in stable A/B compartments",
       subtitle = sprintf("%d/110 MP genes with finite 1 Mb PC1; 0/106 switch A/B compartment",
                          nrow(mpf))) +
  annotate("text", x = 4, y = 0.029,
           label = "Median = 0.0006; range \u22120.019 to 0.030",
           hjust = 0, size = 2.2, colour = "grey35") +
  theme_pub(base_size = 7.5, legend_position = "right")

# Published overlap forest
pub_sum <- fread("04_published_overlap/published_differential_overlap_summary.csv")
pub_sum[, label := c("S12: Ncepi B \u2192 Carcinoma A",
                     "S14: Ncepi A \u2192 Carcinoma B")]
pub_sum[, label := factor(label, levels = rev(label))]
pub_sum[, lab := sprintf("%d/%d genes\nOR %.2f (%.2f\u2013%.2f)\np = %.3f",
                         n_overlap, n_MP110_tested_protein_coding,
                         fisher_OR, fisher_CI_low, fisher_CI_high, fisher_p)]

p_b <- ggplot(pub_sum, aes(x = fisher_OR, y = label)) +
  geom_vline(xintercept = 1, colour = "grey55", linewidth = 0.3, linetype = "dashed") +
  geom_errorbarh(aes(xmin = fisher_CI_low, xmax = fisher_CI_high),
                 height = 0.14, colour = "grey30", linewidth = 0.45) +
  geom_point(size = 2.1, colour = "#0072B2") +
  geom_text(aes(x = 2.6, label = lab), hjust = 0, vjust = 0.5,
            size = 2.05, lineheight = 0.92) +
  scale_x_log10(limits = c(0.25, 10),
                breaks = c(0.25, 0.5, 1, 2, 4, 8),
                labels = c("0.25", "0.5", "1", "2", "4", "8")) +
  labs(x = "Fisher OR (95% CI, log scale)", y = NULL,
       title = "Published differential compartments",
       subtitle = "GENCODE v19 protein-coding background (n = 20,386)") +
  theme_pub(base_size = 7.2, legend_position = "none") +
  theme(panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25),
        axis.text.y = element_text(size = 6.9, lineheight = 1.0))

# Direction concordance at unique-gene level
gene_cons <- mp_pub <- fread("04_published_overlap/MP110_in_published_differential_compartments.csv")
gene_cons <- mp_pub[, .(
  consistent = if (all(is.na(our_delta_consistent))) NA else
    if (all(our_delta_consistent, na.rm = TRUE)) TRUE else
      if (all(!our_delta_consistent, na.rm = TRUE)) FALSE else NA),
  by = mp_gene]
gene_cons[, status := fifelse(is.na(consistent), "Not assessable",
                              fifelse(consistent, "Concordant", "Discordant"))]
cons_tab <- gene_cons[, .N, by = status]
cons_tab[, status := factor(status, levels = c("Concordant", "Discordant", "Not assessable"))]
setorder(cons_tab, status)

p_c <- ggplot(cons_tab, aes(y = "Published\nMP genes", x = N, fill = status)) +
  geom_col(width = 0.52, colour = "white", linewidth = 0.35) +
  geom_text(data = cons_tab[status != "Not assessable"],
            aes(label = N), position = position_stack(vjust = 0.5),
            size = 2.7, colour = "white") +
  geom_text(data = cons_tab[status == "Not assessable"],
            aes(label = N), position = position_stack(vjust = 0.5),
            size = 2.6, colour = "grey15") +
  scale_fill_manual(values = c(Concordant = "#4E79A7", Discordant = "#E6A15A",
                               `Not assessable` = "#C9C9C9"), drop = FALSE) +
  scale_x_continuous(limits = c(0, 22), breaks = seq(0, 20, 5), expand = c(0, 0)) +
  labs(x = "Unique MP genes", y = NULL, fill = NULL,
       title = "Direction concordance",
       subtitle = sprintf("%d unique MP genes (%d entries); 2 not assessable",
                          nrow(gene_cons), nrow(mp_pub))) +
  theme_pub(base_size = 7.2, legend_position = "bottom") +
  theme(panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25),
        legend.box.spacing = unit(1, "pt"))

fig4 <- (p_a / (p_b | p_c)) +
  plot_layout(heights = c(1.25, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 9))
save_plot_bundle(fig4, "06_integration/figures/FigV5_4_MP110_compartment_overlap",
                 width = 7.2, height = 5.9)
cat("FigV5_4 saved.\n")

# -------------------------------------------------------------------------
# Integration tables
# -------------------------------------------------------------------------
qc <- fread("01_qc/library_qc_summary.csv")
lib_corr <- fread("01_qc/pairwise_library_correlation_1Mb_wide.csv")
conc <- fread("02_compartment/compartment_concordance_1Mb.csv")
sw_genes <- fread("02_compartment/genes_in_concordant_switch_bins_1Mb.csv")

key <- rbindlist(list(
  qc[, .(section = "QC", metric = "matrix_total_upper_contacts",
         comparison = library, value = matrix_total_upper,
         n = NA_integer_, note = "1 Mb DLO matrix, upper triangle")],
  qc[, .(section = "QC", metric = "cis_fraction", comparison = library,
         value = round(cis_fraction, 4), n = NA_integer_,
         note = "cis contacts / total contacts")],
  data.table(section = "QC", metric = "pairwise_1Mb_contact_pearson_r",
             comparison = c("Ncepi_vs_Carcinoma_1", "Ncepi_vs_Carcinoma_2",
                            "Carcinoma_1_vs_Carcinoma_2"),
             value = c(lib_corr[library == "Ncepi", Carcinoma_1],
                       lib_corr[library == "Ncepi", Carcinoma_2],
                       lib_corr[library == "Carcinoma_1", Carcinoma_2]),
             n = NA_integer_, note = "log1p normalized 1 Mb contact matrices"),
  conc[, .(section = "Compartment", metric = "PC1_pearson_r",
           comparison = comparison, value = round(pearson_r, 4), n = n_bins,
           note = sprintf("switch bins = %d (%.2f%%)", n_switch, switch_pct))],
  data.table(section = "MP110", metric = "genes_with_finite_1Mb_PC1",
             comparison = "MP110", value = nrow(mpf), n = uniqueN(mp$gene),
             note = sprintf("mapped rows = %d; NA PC1 = %d", nrow(mp),
                            sum(is.na(mp$mean_delta_vs_Ncepi)))),
  data.table(section = "MP110", metric = "concordant_A_B_switch_genes",
             comparison = "MP110", value = sum(mp$switch_both, na.rm = TRUE),
             n = nrow(mpf), note = "no MP gene switches compartment in both carcinoma libraries"),
  data.table(section = "MP110", metric = "mean_delta_median",
             comparison = "Carcinoma_mean_minus_Ncepi", value = median(mp$mean_delta_vs_Ncepi, na.rm = TRUE),
             n = nrow(mpf), note = sprintf("range %.4f to %.4f",
                                           min(mp$mean_delta_vs_Ncepi, na.rm = TRUE),
                                           max(mp$mean_delta_vs_Ncepi, na.rm = TRUE))),
  mp[gene %in% c("ITGB1", "ARPC1B", "ACTR2"),
     .(section = "Candidate", metric = "mean_delta_1Mb",
       comparison = gene, value = round(mean_delta_vs_Ncepi, 4), n = 1L,
       note = sprintf("1 Mb: Ncepi %s / Carc1 %s / Carc2 %s",
                      comp_Ncepi, comp_Carcinoma_1, comp_Carcinoma_2))],
  pub_sum[, .(section = "Published_overlap", metric = "Fisher_OR",
              comparison = direction, value = round(fisher_OR, 4),
              n = n_overlap,
              note = sprintf("%d/%d MP genes; 95%% CI %.2f-%.2f; p = %.3f; %d/%d background protein-coding genes",
                             n_overlap, n_MP110_tested_protein_coding,
                             fisher_CI_low, fisher_CI_high, fisher_p,
                             n_diff_protein_coding, bg_genes_n))]
))
fwrite(key, "06_integration/tables/HiC_v5_key_metrics.csv")

# Per-candidate integrated evidence table
cand_1mb <- mp[gene %in% c("ITGB1", "ARPC1B", "ACTR2"),
               .(gene, chrom, tss, strand,
                 pc1_1Mb_Ncepi = pc1_Ncepi,
                 pc1_1Mb_Carcinoma_1 = pc1_Carcinoma_1,
                 pc1_1Mb_Carcinoma_2 = pc1_Carcinoma_2,
                 comp_Ncepi_1Mb = comp_Ncepi,
                 comp_Carcinoma_1_1Mb = comp_Carcinoma_1,
                 comp_Carcinoma_2_1Mb = comp_Carcinoma_2,
                 delta_mean_1Mb = mean_delta_vs_Ncepi,
                 switch_1Mb = switch_both)]
cand100 <- fread("03_candidate_loci/candidate_genes_compartment_100kb.csv")
cand100_w <- dcast(cand100, gene ~ library,
                   value.var = c("pc1_100kb", "compartment_100kb"))
setnames(cand100_w, c("gene",
                      "pc1_100kb_Carcinoma_1", "pc1_100kb_Carcinoma_2", "pc1_100kb_Ncepi",
                      "comp_Carcinoma_1_100kb", "comp_Carcinoma_2_100kb", "comp_Ncepi_100kb"))
cand100_meta <- unique(cand100[, .(gene, center_bin_100kb = center_bin,
                                   bin_start_100kb = bin_start, bin_end_100kb = bin_end)])
oe <- fread("06_integration/tables/candidate_locus_oe_correlation.csv")
oe_w <- dcast(oe, gene ~ comparison, value.var = "pearson_r")
setnames(oe_w, c("gene", "oe_r_Carcinoma_1_vs_Carcinoma_2",
                 "oe_r_Ncepi_vs_Carcinoma_1", "oe_r_Ncepi_vs_Carcinoma_2"))
cand_out <- merge(cand_1mb, cand100_meta, by = "gene", all.x = TRUE)
cand_out <- merge(cand_out, cand100_w, by = "gene", all.x = TRUE)
cand_out <- merge(cand_out, oe_w, by = "gene", all.x = TRUE)
cand_out[, in_published_B_to_A := FALSE]
cand_out[, in_published_A_to_B := FALSE]
setcolorder(cand_out, c("gene", "chrom", "tss", "strand",
                        "comp_Ncepi_1Mb", "comp_Carcinoma_1_1Mb", "comp_Carcinoma_2_1Mb",
                        "pc1_1Mb_Ncepi", "pc1_1Mb_Carcinoma_1", "pc1_1Mb_Carcinoma_2",
                        "delta_mean_1Mb", "switch_1Mb",
                        "bin_start_100kb", "bin_end_100kb",
                        "comp_Ncepi_100kb", "comp_Carcinoma_1_100kb", "comp_Carcinoma_2_100kb",
                        "pc1_100kb_Ncepi", "pc1_100kb_Carcinoma_1", "pc1_100kb_Carcinoma_2",
                        "oe_r_Ncepi_vs_Carcinoma_1", "oe_r_Ncepi_vs_Carcinoma_2",
                        "oe_r_Carcinoma_1_vs_Carcinoma_2",
                        "in_published_B_to_A", "in_published_A_to_B"))
fwrite(cand_out, "06_integration/tables/candidate_loci_HiC_evidence_v5.csv")
cat("Integration tables saved.\n")