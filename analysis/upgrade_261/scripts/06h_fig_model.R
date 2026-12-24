# 06h_fig_model.R Integrated in-silico model schematic
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
outdir <- file.path(root, "06_integration/figures"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
box <- function(xmin, xmax, ymin, ymax, fill, col = "grey30") geom_rect(data = NULL, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = fill, color = col, linewidth = 0.35)
txt <- function(x, y, label, size = 3, fontface = "plain", color = "black", hjust = 0.5) annotate("text", x = x, y = y, label = label, size = size, fontface = fontface, color = color, hjust = hjust, lineheight = 0.95)
arrow_l <- function(x, xend, y) annotate("segment", x = x, xend = xend, y = y, yend = y, arrow = arrow(length = unit(0.12, "inches"), type = "closed"), linewidth = 0.55, color = "grey35")

p <- ggplot() + xlim(0, 100) + ylim(0, 64) + theme_void() +
  # workflow strip
  annotate("rect", xmin = 1, xmax = 99, ymin = 56.5, ymax = 63.5, fill = "#F5F5F5", color = NA) +
  txt(50, 62.3, "Integrated in silico workflow (public data only; no wet-lab experiments)", size = 4.2, fontface = "bold") +
  txt(3, 60.0, "01 Bulk reference (GEO, ComBat+limma: CSCC 4 cohorts/826 DEG; ADC 2 cohorts/839 DEG; ARPC1B up in both)  →  02 scTAM virtual KO/OE (5000-HVG main, WT once per subtype; 3000-HVG sensitivity)", size = 2.7, hjust = 0) +
  txt(3, 57.9, "→  03 Upstream regulation (DoRothEA, correlation, CellChat)  →  04 Downstream module / TCGA-CESC Cox / exploratory mediation  →  05 DrugReflector AI drug prioritisation", size = 2.7, hjust = 0) +
  # CSCC track
  annotate("rect", xmin = 1, xmax = 99, ymin = 33, ymax = 54.5, fill = "#FDF2F2", color = "#E8B4B4", linewidth = 0.4) +
  txt(3, 52.6, "CSCC track: ITGB1-high TAM", size = 3.9, fontface = "bold", hjust = 0) +
  box(3, 25, 37, 50, "#F8D7DA") + txt(14, 46.6, "Upstream matrix / ligands", size = 3, fontface = "bold") +
  txt(14, 43.2, "LAMC1, FN1, COL6A1/2, THBS1,\nTGFB1/2; ITGA1/3/5/V partners\nCellChat: ANGPT2/ANGPTL2–\nITGA5_ITGB1 → macrophages", size = 2.55) +
  box(29, 47, 37, 50, "#F4C7C3", col = "#B2182B") + txt(38, 46.4, "ITGB1", size = 4.6, fontface = "bold.italic", color = "#8B0000") +
  txt(38, 42.0, "CSCC TAM MP-high candidate\n137 shared KO/OE genes\n(3000-HVG: rho=0.87)", size = 2.5) +
  box(51, 76, 37, 50, "#FBE5D6") + txt(63.5, 46.6, "Direct TF / co-expression", size = 3, fontface = "bold") +
  txt(63.5, 42.2, "TEAD1 (+), PAX6 (+), KLF6 (+),\nMEF2A (+), FOXM1 (+), ESR1 (+);\nZEB1 (−); TGFB1/2–SMAD context", size = 2.55) +
  box(80, 98, 37, 50, "#E2EFDA") + txt(89, 46.6, "Downstream programmes", size = 3, fontface = "bold") +
  txt(89, 42.0, "Lipid / cholesterol efflux,\nlysosome, scavenger uptake,\nIFN-γ / inflammatory TME\n(ORA: LPL clearance, lysosome)", size = 2.45) +
  arrow_l(25.4, 28.6, 43.5) + arrow_l(47.4, 50.6, 43.5) + arrow_l(76.4, 79.6, 43.5) +
  txt(50, 34.8, "TCGA-CSCC OS: ITGB1 HR 1.61/SD (P=0.001); module–immune rho 0.35–0.71; exploratory mediation OS −11.9% (boot P=0.048), DSS −15.8% (P=0.016)", size = 2.55, color = "grey20") +
  # ADC track
  annotate("rect", xmin = 1, xmax = 99, ymin = 9.5, ymax = 31, fill = "#F2F7FD", color = "#B4C7E0", linewidth = 0.4) +
  txt(3, 29.1, "ADC track: Arp2/3–WAVE / ARPC1B–ACTR2 TAM", size = 3.9, fontface = "bold", hjust = 0) +
  box(3, 25, 13.5, 26.5, "#D6E4F0") + txt(14, 23.2, "Arp2/3 complex + WAVE regulators", size = 3, fontface = "bold") +
  txt(14, 19.8, "ARPC4, ARPC1A, ARPC2/3/5,\nRAC1/2, CFL1, WASL/WASF2,\nWIPF2, ABI1, ELF1\n(TCGA + scTAM concordant)", size = 2.55) +
  box(29, 47, 13.5, 26.5, "#BDD7EE", col = "#2166AC") + txt(38, 22.8, "ARPC1B / ACTR2", size = 4.2, fontface = "bold.italic", color = "#08306B") +
  txt(38, 18.5, "ADC TAM candidate\nARPC1B: 56 KO / 54 OE sig;\nACTR2: 57 KO / 55 OE sig", size = 2.45) +
  box(51, 76, 13.5, 26.5, "#DDEBF7") + txt(63.5, 23.2, "Downstream programmes", size = 3, fontface = "bold") +
  txt(63.5, 18.8, "E2F targets, G2/M checkpoint,\nMYC targets, DNA replication,\nRho GTPase effectors / formins,\nmitotic spindle & DNA repair", size = 2.45) +
  box(80, 98, 13.5, 26.5, "#E2EFDA") + txt(89, 23.2, "Survival readout (exploratory)", size = 3, fontface = "bold") +
  txt(89, 19.0, "TCGA ADC n=41, 10 OS events:\nARPC1B HR 2.12 (P=0.067);\nACTR2 HR 1.88 (P=0.034);\nmodules NS; no mediation", size = 2.45) +
  arrow_l(25.4, 28.6, 20) + arrow_l(47.4, 50.6, 20) + arrow_l(76.4, 79.6, 20) +
  # drug band
  annotate("rect", xmin = 1, xmax = 99, ymin = 0.8, ymax = 7.5, fill = "#FFF8E1", color = "#E0C97F", linewidth = 0.4) +
  txt(3, 6.0, "05 DrugReflector (computational priority; BRD IDs only, no efficacy claim)", size = 3.4, fontface = "bold", hjust = 0) +
  txt(3, 3.9, "CSCC meta & ADC meta Tumor-vs-Normal: shared top-1 BRD-K53581288; shared top-100 hits include BRD-K49685476; ADC meta vs GSE145372 top-100 overlap 54/100.", size = 2.5, hjust = 0) +
  txt(3, 2.0, "Positive/negative signatures are not simple reverses (weak correlation), so disease-direction signatures are reported separately. Computational priority only; no efficacy claim.", size = 2.5, hjust = 0) +
  # separator note
  txt(50, 32.2, "Both subtypes: bulk ARPC1B is up-regulated, but ITGB1/ACTR2 are absent from the merged 5,562-gene background (NA, not negative); 3000-HVG sensitivity is robust for CSCC ITGB1 but sparse for ADC ARPC1B (3 sig genes; distance rho 0.93).", size = 2.35, color = "grey30")

ggsave(file.path(outdir, "Fig7_integrated_model.pdf"), p, width = 14, height = 9.0, device = cairo_pdf)
ggsave(file.path(outdir, "Fig7_integrated_model.png"), p, width = 14, height = 9.0, dpi = 300)
cat("saved Fig7\n")