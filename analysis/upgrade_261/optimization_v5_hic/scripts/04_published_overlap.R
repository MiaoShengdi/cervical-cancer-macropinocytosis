# 04_published_overlap.R
# Compare 110 macropinocytosis genes with published Ncepi vs Carcinoma*
# differential compartment/interaction gene tables (Supplementary Tables S12-S16).
# Enrichment test uses GENCODE v19 protein-coding genes as background; legacy
# MP110 symbols are mapped to their hg19/GENCODE v19 aliases before matching.

setwd("E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v5_hic")
source("scripts/01_hic_common.R")
suppressPackageStartupMessages({
  library(readxl)
  library(data.table)
})
dir.create("04_published_overlap", showWarnings = FALSE)
xls <- file.path(hic_dir, "metadata/supplementary/Supplementary_Tables.xls")
mp <- unique(fread(file.path(inputs_dir, "MP110_genes.txt"), header = FALSE)$V1)
comp_mp <- fread("02_compartment/MP110_compartment_1Mb.csv")

# GENCODE v19 gene attributes (UCSC table): geneId, geneName, geneType
attrs <- unique(fread(file.path(inputs_dir, "wgEncodeGencodeAttrsV19.txt.gz"),
                      header = FALSE, sep = "\t", select = 1:3))
setnames(attrs, c("gene_id", "gene", "gene_type"))
pc_genes <- unique(attrs[gene_type == "protein_coding", gene])

# Legacy MP110 symbols -> hg19/GENCODE v19 symbols
alias_map <- c(
  CYRIA = "FAM49A", CYRIB = "FAM49B", CARMIL1 = "LRRC16A",
  SEPTIN2 = "SEPT2", SEPTIN6 = "SEPT6", SEPTIN7 = "SEPT7",
  SEPTIN9 = "SEPT9", SEPTIN11 = "SEPT11"
)
mp_map <- ifelse(mp %in% names(alias_map), alias_map[mp], mp)
names(mp_map) <- mp
mp_pc <- unique(mp_map[mp_map %in% pc_genes])
pub_to_mp <- setNames(names(mp_map), unname(mp_map))

read_diff <- function(sheet, direction) {
  d <- as.data.table(read_excel(xls, sheet = sheet, col_names = FALSE))
  # columns: chr, bin_start, bin_end, PC1_carcinoma, PC1_Ncepi, type, gene chr...gene symbol
  setnames(d, c("bin_chrom", "bin_start", "bin_end", "pc1_a", "pc1_b", "type",
                "gene_chrom", "gene_start", "gene_end", "strand", "gene"))
  d <- d[!is.na(gene) & nzchar(as.character(gene))]
  d[, gene := as.character(gene)]
  d[, direction := direction]
  d[, sheet := sheet]
  d
}
s12 <- read_diff("Table S12Ncepi_Cacinoma_B_A.gen", "B_to_A")
s14 <- read_diff("Table S14Ncepi_Cacinoma_A_B.gen", "A_to_B")
diff_all <- rbindlist(list(s12, s14), fill = TRUE)

# unique gene-level table (keep one row per gene + direction; a gene could appear in both)
gene_dir <- unique(diff_all[, .(gene, direction, sheet,
                                bin_chrom, bin_start, bin_end, pc1_a, pc1_b)])
gene_dir[, mp_gene := ifelse(gene %in% names(pub_to_mp), pub_to_mp[gene], gene)]
gene_dir[, is_MP110 := mp_gene %in% mp]

# Overlap summary and Fisher enrichment (protein-coding background, GENCODE v19)
bg_non_mp <- length(setdiff(pc_genes, mp_pc))
summ <- rbindlist(lapply(c("B_to_A", "A_to_B"), function(dir) {
  g <- unique(gene_dir[direction == dir, gene])
  g_pc <- intersect(g, pc_genes)
  ov <- intersect(mp_pc, g_pc)
  a <- length(ov)
  b <- length(setdiff(mp_pc, g_pc))
  c_n <- length(setdiff(g_pc, mp_pc))
  d_n <- bg_non_mp - c_n
  ft <- fisher.test(matrix(c(a, b, c_n, d_n), nrow = 2))
  data.table(direction = dir,
             n_diff_genes = length(g),
             n_diff_protein_coding = length(g_pc),
             n_MP110 = length(mp),
             n_MP110_tested_protein_coding = length(mp_pc),
             n_overlap = a,
             pct_MP110_in_diff = 100 * a / length(mp_pc),
             bg_genes_n = length(pc_genes),
             bg_non_MP_n = bg_non_mp,
             fisher_OR = unname(ft$estimate),
             fisher_CI_low = ft$conf.int[1],
             fisher_CI_high = ft$conf.int[2],
             fisher_p = ft$p.value)
}))
print(summ)
fwrite(summ, "04_published_overlap/published_differential_overlap_summary.csv")

# MP110 genes in published differential compartments, with our 1 Mb delta
mp_pub <- gene_dir[is_MP110 == TRUE]
mp_pub <- merge(mp_pub, comp_mp[, .(gene, chrom, tss, pc1_Ncepi, pc1_Carcinoma_1,
                                    pc1_Carcinoma_2, delta_Carc1_vs_Ncepi,
                                    delta_Carc2_vs_Ncepi, mean_delta_vs_Ncepi,
                                    comp_Ncepi, comp_Carcinoma_1, comp_Carcinoma_2)],
                by.x = "mp_gene", by.y = "gene", all.x = TRUE)
mp_pub[, expected_delta_sign := ifelse(direction == "B_to_A", 1, -1)]
mp_pub[, our_delta_consistent := ifelse(is.na(mean_delta_vs_Ncepi), NA,
                                        sign(mean_delta_vs_Ncepi) == expected_delta_sign)]
setcolorder(mp_pub, c("mp_gene", "gene", "direction", "sheet", "is_MP110"))
fwrite(mp_pub, "04_published_overlap/MP110_in_published_differential_compartments.csv")

# Candidate genes presence
cand_check <- data.table(
  gene = c("ITGB1", "ARPC1B", "ACTR2"),
  in_published_B_to_A = c("ITGB1", "ARPC1B", "ACTR2") %in% unique(s12$gene),
  in_published_A_to_B = c("ITGB1", "ARPC1B", "ACTR2") %in% unique(s14$gene)
)
print(cand_check)
fwrite(cand_check, "04_published_overlap/candidate_genes_in_published_tables.csv")

# Table S16: chr19 differential interaction genes (gene symbol in column 9, ENSG in column 8)
d16 <- as.data.table(read_excel(xls, sheet = "Table S16Chr19 diff inter. gene", col_names = FALSE))
if (ncol(d16) >= 9) {
  g16 <- unique(na.omit(as.character(d16[[9]])))
  g16 <- g16[nzchar(g16)]
  ov16 <- intersect(g16, mp)
  cat("S16 chr19 diff interaction genes:", length(g16), "; MP110 overlap:", length(ov16), "\n")
  if (length(ov16) > 0) print(ov16)
  fwrite(data.table(gene = ov16), "04_published_overlap/MP110_in_S16_chr19_diff_interaction_genes.csv")
  fwrite(data.table(gene = g16), "04_published_overlap/S16_chr19_diff_interaction_genes_all.csv")
}

# Direction consistency summary (unique MP genes)
if (nrow(mp_pub) > 0) {
  cat("MP110 genes in published differential compartments: rows =", nrow(mp_pub),
      "; unique MP genes =", uniqueN(mp_pub$mp_gene), "\n")
  gene_cons <- mp_pub[, .(
    n_entries = .N,
    consistent = if (all(is.na(our_delta_consistent))) NA else
      if (all(our_delta_consistent, na.rm = TRUE)) TRUE else
        if (all(!our_delta_consistent, na.rm = TRUE)) FALSE else NA),
    by = mp_gene]
  cat("Direction consistency (unique genes): consistent =",
      sum(gene_cons$consistent %in% TRUE), "/", nrow(gene_cons),
      "; not assessable =", sum(is.na(gene_cons$consistent)), "\n")
}