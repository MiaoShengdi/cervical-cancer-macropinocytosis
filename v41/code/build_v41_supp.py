# -*- coding: utf-8 -*-
"""Build Supplementary_Tables_v41.xlsx from the v40 workbook, updating changed sheets and adding S31-S42."""
import os, shutil
import numpy as np
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript"
SRC = os.path.join(BASE, "v40_high_density", "Supplementary_Tables_v40.xlsx")
DST = os.path.join(BASE, "v41_high_density", "Supplementary_Tables_v41.xlsx")
ST = os.path.join(BASE, "v41_high_density", "source_tables")
shutil.copyfile(SRC, DST)
wb = openpyxl.load_workbook(DST)

for s in ["S8_FourStage_Composition", "S10_Spatial_Controls", "S14_Spatial_Neighbourhood",
          "S24_FourStage_Matched_Genes", "S27_Reproducibility_Map",
          "S2_Depth", "S6_MPscore_Epithelial", "S7_Meta_Sensitivity", "S16_Independent_Niche_Matched", "S28_Multiplicity_Sensitivity", "S30_Analysis_Set_Accounting"]:
    if s in wb.sheetnames:
        del wb[s]

HDR_FILL = PatternFill("solid", fgColor="1F4E79")
HDR_FONT = Font(color="FFFFFF", bold=True, size=10)
THIN = Side(style="thin", color="D9D9D9")
BORDER = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)

def add_df(name, df, width_max=52):
    ws = wb.create_sheet(name[:31])
    cols = list(df.columns)
    ws.append(cols)
    for j in range(1, len(cols) + 1):
        c = ws.cell(row=1, column=j); c.fill = HDR_FILL; c.font = HDR_FONT
        c.alignment = Alignment(wrap_text=True, vertical="center", horizontal="center")
    for rec in df.itertuples(index=False):
        vals = []
        for v in rec:
            if isinstance(v, (float, np.floating)):
                vals.append(None if not np.isfinite(v) else float(v))
            elif isinstance(v, (np.integer,)):
                vals.append(int(v))
            elif isinstance(v, (np.bool_,)):
                vals.append(bool(v))
            else:
                vals.append(v)
        ws.append(vals)
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions
    for j, c in enumerate(cols, 1):
        width = max(10, min(width_max, max([len(str(c))] + [len(str(x)) for x in df[c].head(200).tolist()]) + 2))
        ws.column_dimensions[get_column_letter(j)].width = width
    for row in ws.iter_rows(min_row=2, max_row=min(ws.max_row, 2000)):
        for c in row:
            c.border = BORDER
    return ws

# ---------- updated existing tables ----------
add_df("S2_Weighting_Scheme_Ranges", pd.read_csv(os.path.join(ST, "v41_weighting_scheme_ranges.csv")))
add_df("S6_Restricted_Epithelial", pd.read_csv(os.path.join(ST, "v41_epithelial_restricted_overlap.csv")))
add_df("S7_Platform_Sensitivity", pd.read_csv(os.path.join(ST, "v41_platform_sensitivity_loo_recomputed.csv")))

# ---------- 27-test matched-control family ----------
nn = pd.read_csv(os.path.join(ST, "ind_niche_matched_controls_summary.csv"))
nn = nn.rename(columns={"neighbor_type": "target", "bh_q_across_27_matched_controls": "bh_q_27"})
nn["test_type"] = "NNLS compartment"; nn["n_controls"] = 50
mk = pd.read_csv(os.path.join(ST, "ind_marker_module_matched_controls.csv"))
mk = mk.rename(columns={"module": "target", "bh_q_across_27_matched_controls": "bh_q_27"})
mk["test_type"] = "marker-module"
cols = ["test_type", "candidate", "target", "n_controls", "observed_diff", "control_mean", "control_q025", "control_q975",
        "empirical_p_greater", "empirical_p_less", "empirical_p_two_sided", "bh_q_27"]
all27 = pd.concat([nn[cols], mk[cols]], ignore_index=True)
all27["raw_P_lt_0.05"] = all27.empirical_p_two_sided < 0.05
all27.to_csv(os.path.join(ST, "v41_matched_controls_27tests.csv"), index=False)
add_df("S16_MatchedControl_27Tests", all27)

# ---------- nine-gene wide audit ----------
bulk = pd.read_csv(os.path.join(ST, "v39_MP110_CSCC_bulk_screen.csv"))
summ = pd.read_csv(os.path.join(ST, "v41_tcga_9genes_summary.csv"))
tc = pd.read_csv(os.path.join(ST, "v41_tcga_survival_9genes.csv"))
tc_c = tc[tc.cohort.str.contains("CSCC")].set_index("gene"); tc_a = tc[tc.cohort.str.contains("ADC")].set_index("gene")
g4 = pd.read_csv(os.path.join(ST, "v41_gse44001_dfs_9genes.csv")).set_index("gene")
sp = pd.read_csv(os.path.join(ST, "v41_independent_spatial_9genes.csv")).set_index("gene")
mir = pd.read_csv(os.path.join(ST, "v41_tcga_9genes_top_negative_mirna.csv")); mir = mir[mir.rank_negative == 1].set_index("gene")
genes = ["GSK3B", "ARPC1B", "PIK3CA", "ITGB1", "SLC38A7", "ARPC5", "PARD6B", "CTNNB1", "DHODH"]
verdict = {
 "GSK3B": "Screen-positive (up); strong CNV association and positive epithelial-adjusted single-section signal; survival/protein not tested; not validated.",
 "ARPC1B": "Screen-positive (up); reproducible CSCC bulk and tissue protein support; ADC extension, adjusted external DFS and malignant-spot criteria failed; not validated.",
 "PIK3CA": "Screen-positive (up); CNV/methylation association only; spatial estimate positive but uncertain; not validated.",
 "ITGB1": "Screen-positive (up) but platform-sensitive; TCGA-CSCC OS only; external DFS and malignant-spot criteria failed; less negative than matched fibroblast controls but not a positive niche; not validated.",
 "SLC38A7": "Screen-positive (up); weak TCGA-CSCC OS signal only; spatial near zero; not validated.",
 "ARPC5": "Screen-positive (up); CNV association only; spatial positive but uncertain; not validated.",
 "PARD6B": "Screen-positive (down); positive epithelial-adjusted spatial signal and GSE44001 DFS association; no protein or single-cell test; non-validated hypothesis.",
 "CTNNB1": "Screen-positive (down); CNV association only; negative spatial difference; not validated.",
 "DHODH": "Screen-positive (down); CNV/methylation association only; spatial near zero; not validated.",
}
rows = []
for g in genes:
    b = bulk[bulk.gene == g].iloc[0]; s = summ[summ.gene == g].iloc[0]
    row = {"gene": g, "bulk_direction": "higher" if b.logFC_random > 0 else "lower", "bulk_log2FC": b.logFC_random,
           "bulk_P": b.P_random, "bulk_q110": b.q110_random, "bulk_I2": b.I2, "bulk_k": b.CSCC_k,
           "tcga_cnv_rho": s.cnv_rho, "tcga_promoter_methylation_rho": s.methylation_rho,
           "top_negative_mirna_id": mir.loc[g, "miRNA_id"], "top_negative_mirna_rho": mir.loc[g, "rho"], "top_negative_mirna_fdr": mir.loc[g, "fdr"],
           "tme_macrophage_rho": s.tme_Macrophage_rho, "tme_CAF_rho": s.tme_CAF_rho,
           "tme_endothelial_rho": s.tme_Endothelial_rho, "tme_Tcell_rho": s.tme_T_cell_rho,
           "tcga_4block_R2": s.var_r2, "tcga_4block_adj_R2": s.var_adj_r2,
           "tcga_cscc_OS_HR": tc_c.loc[g, "HR"], "tcga_cscc_OS_P": tc_c.loc[g, "P"], "tcga_cscc_OS_events": tc_c.loc[g, "events"],
           "tcga_adc_OS_HR": tc_a.loc[g, "HR"], "tcga_adc_OS_P": tc_a.loc[g, "P"], "tcga_adc_OS_events": tc_a.loc[g, "events"],
           "gse44001_DFS_HR_uni": g4.loc[g, "HR_uni"], "gse44001_DFS_P_uni": g4.loc[g, "P_uni"],
           "gse44001_DFS_HR_adj": g4.loc[g, "HR_adj"], "gse44001_DFS_P_adj": g4.loc[g, "P_adj"],
           "ind_spatial_depth_weighted_diff": sp.loc[g, "depth_weighted_diff"], "ind_spatial_ci_low": sp.loc[g, "ci_low"], "ind_spatial_ci_high": sp.loc[g, "ci_high"],
           "ind_spatial_full_slice_wls_epithelial_beta": sp.loc[g, "wls_epithelial_beta"], "ind_spatial_full_slice_wls_P": sp.loc[g, "wls_epithelial_p"],
           "ind_spatial_detection_malignant": sp.loc[g, "detection_mal"], "ind_spatial_detection_normal": sp.loc[g, "detection_nor"],
           "verdict": verdict[g]}
    rows.append(row)
audit = pd.DataFrame(rows)
audit.to_csv(os.path.join(ST, "v41_nine_gene_audit.csv"), index=False)
add_df("S31_NineGene_Audit", audit, width_max=60)

add_df("S32_NineGene_Spatial", pd.read_csv(os.path.join(ST, "v41_independent_spatial_9genes.csv")))
add_df("S33_Transcriptome_AllGenes", pd.read_csv(os.path.join(ST, "v41_ind_all_gene_malignant_normal_summary.csv")))
add_df("S34_MPscore_Distribution_Stats", pd.read_csv(os.path.join(ST, "v41_mp_distribution_stats.csv")))
add_df("S35_SpotType_Depth_Summary", pd.read_csv(os.path.join(ST, "v41_spottype_depth_summary.csv")))
add_df("S36_Restricted_Deciles", pd.read_csv(os.path.join(ST, "v41_epithelial_decile_distribution.csv")))
add_df("S37_GSE44001_NineGene_DFS", pd.read_csv(os.path.join(ST, "v41_gse44001_dfs_9genes.csv")))
add_df("S38_Methylation_Probes", pd.read_csv(os.path.join(ST, "v41_methylation_probes_9genes.csv")))
mk9 = pd.read_csv(os.path.join(ST, "v41_tcga_9genes_scc_marker_correlations.csv"))
mkac = pd.read_csv(os.path.join(ST, "v41_tcga_actr2_scc_marker_correlations.csv"))
add_df("S39_TCGA_SCC_Markers_n250", pd.concat([mk9, mkac], ignore_index=True))
add_df("S40_MatchedControl_5Nominal", pd.read_csv(os.path.join(ST, "v41_five_raw_significant_matched_tests.csv")))
add_df("S41_Platform_Cohorts", pd.read_csv(os.path.join(ST, "v41_platform_sensitivity_cohorts.csv")))

# ---------- rebuilt S28: independent-section 27-test family only ----------
p27 = np.sort(all27.empirical_p_two_sided.values.astype(float))
m = len(p27)
holm = np.minimum(1.0, np.maximum.accumulate((m - np.arange(m)) * p27))
s28 = pd.DataFrame([{
    "family": "independent_section_27", "n_tests": 27, "min_raw_p": float(p27.min()),
    "n_raw_p_lt_005": int((p27 < 0.05).sum()),
    "min_BH_q": float(all27.bh_q_27.min()), "n_BH_q_lt_005": int((all27.bh_q_27 < 0.05).sum()),
    "min_Holm_p": float(holm.min()), "n_Holm_p_lt_005": int((holm < 0.05).sum()),
    "note": "BH and Holm across all 27 matched-control tests (15 NNLS + 12 marker-module); four-stage family rows removed with the withdrawn layer."}])
s28.to_csv(os.path.join(ST, "v41_multiplicity_27test_only.csv"), index=False)
add_df("S28_Multiplicity_Sensitivity", s28)

# ---------- rebuilt S30: drop the withdrawn GSE208654 four-stage row ----------
wbook = openpyxl.load_workbook(os.path.join(BASE, "v40_high_density", "Supplementary_Tables_v40.xlsx"), read_only=True)
ws30 = wbook["S30_Analysis_Set_Accounting"]
rows30 = [[c for c in r] for r in ws30.iter_rows(values_only=True)]
hdr30, body30 = rows30[0], rows30[1:]
body30 = [r for r in body30 if not str(r[0]).strip().startswith("11.")]
df30 = pd.DataFrame(body30, columns=hdr30)
wbook.close()
df30.to_csv(os.path.join(ST, "v41_analysis_set_accounting.csv"), index=False)
add_df("S30_Analysis_Set_Accounting", df30, width_max=70)

# ---------- README ----------
if "README" in wb.sheetnames:
    del wb["README"]
ws = wb.create_sheet("README", 0)
readme = [
 ["Supplementary Tables v41 — cervical cancer macropinocytosis evidence-grading audit", ""],
 ["", ""],
 ["Important changes from v40", ""],
 ["Withdrawn", "S8, S10, S14, S24 and S27 (and Supplementary Figure S1) depended on a four-stage spatial layer built with two non-public in-house single-cell references. The original ethics statement did not cover secondary use of those references; the layer was removed from the manuscript and this workbook, the four-stage rows in S28 were removed, and the GSE208654 four-stage row in S30 was removed. No result in v41 depends on it."],
 ["Corrected", "TCGA-CESC analyses now use 303 unique primary tumours; the earlier n = 259 SCC marker table counted duplicate aliquots and has been replaced by n = 250 (S39). ADC discovery (18/16, k=2) and extended (22/20, k=3) sample sizes are shown separately in main Table 1."],
 ["Extended", "The audit now covers all nine screen-positive genes (GSK3B, ARPC1B, PIK3CA, ITGB1, SLC38A7, ARPC5, PARD6B, CTNNB1, DHODH); ACTR2 is retained as a negative worked example."],
 ["", ""],
 ["Sheet", "Content"],
 ["S1_Survival", "Unchanged v40 survival robustness tables (focal candidates; TCGA and GSE44001)."],
 ["S2_Weighting_Scheme_Ranges", "v41 replacement: four weighting schemes and full ranges for ITGB1, ARPC1B, ACTR2, MPscore."],
 ["S3_MP110_Genes", "110-gene set definition (unchanged)."],
 ["S4_MPscore_LOO", "MPscore leave-one-out sensitivity (unchanged)."],
 ["S5_MPscore_Genes", "99 detected MPscore genes (unchanged)."],
 ["S6_Restricted_Epithelial", "v41 replacement: all-spot vs restricted epithelial deciles 2–8 estimands, positivity diagnostics and focal-candidate restricted estimates."],
 ["S7_Platform_Sensitivity", "v41 replacement: platform replacement (not addition) and leave-one-out results with corrected ARPC1B P range."],
 ["S9_Spatial_Enrichment", "Same-cohort GSE208654 spatial enrichment, descriptive only (unchanged)."],
 ["S11_Author_State_Summary", "Author-defined state summaries, descriptive only (unchanged)."],
 ["S12_Author_State_Tests", "Author-defined state tests, descriptive only (unchanged)."],
 ["S13_CAF_Correlations", "CAF correlations, descriptive only (unchanged)."],
 ["S15_Independent_Niche_Raw", "Uncalibrated independent-section neighbourhood summaries, audit only (unchanged)."],
 ["S16_MatchedControl_27Tests", "v41 replacement: all 27 matched-control tests (15 NNLS + 12 marker-module) with raw two-sided P and BH q; five raw P < 0.05, all q = 0.212."],
 ["S17_MarkerModule_Niche", "Marker-module neighbourhood summaries (unchanged)."],
 ["S18_MarkerModule_Matched", "Marker-module matched controls (unchanged)."],
 ["S19_MarkerModule_Correlations", "Marker-module correlations (unchanged)."],
 ["S20_SpotMap_Niche", "Author-defined SpotMap neighbourhood summaries (unchanged, audit only)."],
 ["S21_Deconv_vs_SpotMap", "Deconvolution vs SpotMap comparison (unchanged)."],
 ["S22_SpotType_Means", "SpotType means (unchanged)."],
 ["S23_Matched_Controls", "Matched-control gene panels (unchanged)."],
 ["S25_NNLS_Simulation_Benchmark", "Per-compartment simulation benchmark; macrophage r=0.904, epithelial 0.654, SMC 0.626; circular reference, descriptive only."],
 ["S26_MP110_CSCC_Bulk_Screen", "110-gene CSCC bulk screen (95 evaluable; six higher, three lower)."],
 ["S28_Multiplicity_Sensitivity", "v41 replacement: independent-section 27-test family only (BH and Holm); four-stage rows removed with the withdrawn layer."],
 ["S29_Module_Signed_MPscore", "Module and sign-oriented MPscore results (unchanged)."],
 ["S30_Analysis_Set_Accounting", "v41 replacement: independent-section analysis-set accounting (stages 1–10); the GSE208654 four-stage row that cited the withdrawn Supplementary Figure S1 was removed."],
 ["S31_NineGene_Audit", "v41 new: wide nine-gene audit across bulk, TCGA multi-omics/OS, GSE44001 DFS and independent-section spatial; includes scope and verdict."],
 ["S32_NineGene_Independent_Spatial", "v41 new: nine-gene independent-section depth-weighted, unweighted and full-slice epithelial-WLS estimates."],
 ["S33_Transcriptome_AllGenes", "v41 new: all 55,099 genes exported from the independent section with malignant/normal means, detection, SD and standardized difference."],
 ["S34_MPscore_Distribution_Stats", "v41 new: MPscore percentile and random-set specificity statistics."],
 ["S35_SpotType_Depth_Summary", "v41 new: nCount and nFeature by SpotType (malignant n=4,914; normal n=2,621)."],
 ["S36_Restricted_Deciles", "v41 new: epithelial decile counts, within-decile MPscore differences and harmonic weights."],
 ["S37_GSE44001_NineGene_DFS", "v41 new: GSE44001 univariable and adjusted DFS for the nine genes plus ACTR2."],
 ["S38_Methylation_Probes", "v41 new: HM450 probe annotation for the nine genes (163 probes)."],
 ["S39_TCGA_SCC_Markers_n250", "v41 new: corrected 250 primary SCC marker-score correlations for nine genes plus ACTR2."],
 ["S40_MatchedControl_5Nominal", "v41 new: the five raw two-sided P < 0.05 tests of the 27-test family (all BH q = 0.212)."],
 ["S41_Platform_Cohorts", "v41 new: per-cohort platform-sensitivity values."],
 ["", ""],
 ["Data sources", "GSE39001, GSE9750, GSE7803, GSE6473, GSE145372, GSE63514, GSE168652, GSE171894, GSE208654, GSE44001; TCGA-CESC; HPA; Science Data Bank DOI 10.57760/sciencedb.11624. No new human data."],
]
for r in readme:
    ws.append(r)
ws.column_dimensions["A"].width = 34; ws.column_dimensions["B"].width = 120
for cell in ["A1"]:
    ws[cell].font = Font(bold=True, size=12, color="1F4E79")
for row in ws.iter_rows(min_row=1, max_row=ws.max_row):
    ws.cell(row=row[0].row, column=2).alignment = Alignment(wrap_text=True, vertical="top")
ws.freeze_panes = "A2"

# Put sheets in numeric order after README
order = ["README"]
for s in wb.sheetnames:
    if s != "README":
        order.append(s)
def key(s):
    if s.startswith("S"):
        try: return int(s[1:].split("_")[0])
        except Exception: return 999
    return 998
order = ["README"] + sorted([s for s in wb.sheetnames if s != "README"], key=key)
wb._sheets = [wb[s] for s in order]
wb.save(DST)
print("saved", DST, len(wb.sheetnames), "sheets")
print(wb.sheetnames)

