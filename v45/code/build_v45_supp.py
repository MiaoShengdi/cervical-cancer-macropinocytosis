# -*- coding: utf-8 -*-
"""Build Supplementary_Tables_v45.xlsx from the v44 workbook, updating S1/S2/S6/S31 and adding S51 and README."""
import os, shutil
import numpy as np
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript"
SRC = os.path.join(BASE, "v44_high_density", "Supplementary_Tables_v44.xlsx")
DST = os.path.join(BASE, "v45_high_density", "Supplementary_Tables_v45.xlsx")
ST = os.path.join(BASE, "v45_high_density", "source_tables")
shutil.copyfile(SRC, DST)
wb = openpyxl.load_workbook(DST)

for s in ["S1_Survival", "S2_Weighting_Scheme_Ranges", "S6_Restricted_Epithelial", "S31_NineGene_Audit", "S48_NineGene_Window_Sensitivity", "S49_GSE44001_Adj_Sensitivity", "S50_TCGA_ZeroTime_Censoring", "README"]:
    if s in wb.sheetnames:
        del wb[s]
# drop inherited nine-gene extension sheets before appending them once (and any suffixed duplicates)
for s in list(wb.sheetnames):
    if s.startswith(("S42_", "S43_", "S44_", "S45_", "S46_", "S47_", "S48_", "S49_", "S50_", "S51_")):
        del wb[s]

# remove internal wording inherited from the source workbook
if "S28_Multiplicity_Sensitivity" in wb.sheetnames:
    for row in wb["S28_Multiplicity_Sensitivity"].iter_rows():
        for c in row:
            if isinstance(c.value, str) and "four-stage" in c.value.lower():
                c.value = "BH and Holm across all 27 matched-control tests (15 NNLS + 12 marker-module)."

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

# ---------- updated v45 sheets ----------
add_df("S2_Weighting_Scheme_Ranges", pd.read_csv(os.path.join(ST, "v41_weighting_scheme_ranges.csv")))
add_df("S6_Restricted_Epithelial", pd.read_csv(os.path.join(ST, "v41_epithelial_restricted_overlap.csv")))
# ---------- S31: nine screen-positive genes plus ACTR2 as negative worked example ----------
audit = pd.read_csv(os.path.join(ST, "v42_nine_gene_audit.csv"))
pl = pd.read_csv(os.path.join(ST, "v42_bulk_platform_loo_9genes.csv")).set_index("gene").loc["ACTR2"]
adc = pd.read_csv(os.path.join(ST, "v42_bulk_adc_9genes.csv")).set_index("gene").loc["ACTR2"]
sp = pd.read_csv(os.path.join(ST, "v41_independent_spatial_9genes.csv")).query("gene == 'ACTR2'").iloc[0]
rs = pd.read_csv(os.path.join(ST, "v42_independent_spatial_restricted_9genes.csv")).query("gene == 'ACTR2'").iloc[0]
scr = pd.read_csv(os.path.join(ST, "v39_MP110_CSCC_bulk_screen.csv")).query("gene == 'ACTR2'").iloc[0]
mm = pd.read_csv(os.path.join(ST, "v44_tcga_actr2_summary.csv")).iloc[0]
tme = pd.read_csv(os.path.join(ST, "v44_tcga_actr2_tme_correlations.csv")).set_index("tme_score")
mir = pd.read_csv(os.path.join(ST, "v44_tcga_10genes_top_negative_mirna.csv")).query("gene == 'ACTR2'").iloc[0]
sv = pd.read_csv(os.path.join(ST, "v41_tcga_survival_9genes.csv")).query("gene == 'ACTR2'").set_index("cohort")
dfs = pd.read_csv(os.path.join(ST, "v41_gse44001_dfs_9genes.csv")).query("gene == 'ACTR2'").iloc[0]
actr2 = {
    "gene": "ACTR2",
    "bulk_direction": "mixed (screen-negative; I2=90.1%)",
    "bulk_log2FC": pl["primary_logFC"], "bulk_P": pl["primary_P"], "bulk_q110": scr["q110_random"],
    "bulk_I2": pl["primary_I2"], "bulk_k": pl["primary_k"],
    "bulk_platform_mode": "GPL6244 replaces GPL201",
    "bulk_platform_logFC": pl["sensitivity_logFC"], "bulk_platform_P": pl["sensitivity_P"],
    "bulk_platform_I2": pl["sensitivity_I2"], "bulk_platform_direction_concordant": bool(pl["direction_concordant_sensitivity"]),
    "loo_P_min": pl["loo_P_min"], "loo_P_max": pl["loo_P_max"],
    "adc_discovery_k": adc["discovery_k"], "adc_discovery_logFC": adc["discovery_logFC"],
    "adc_discovery_P": adc["discovery_P"], "adc_extended_k": adc["extended_k"],
    "adc_extended_logFC": adc["extended_logFC"], "adc_extended_P": adc["extended_P"],
    "adc_extended_I2": adc["extended_I2"],
    "tcga_cnv_rho": mm["cnv_rho"], "tcga_promoter_methylation_rho": mm["methylation_rho"],
    "top_negative_mirna_id": mir["miRNA_id"],
    "top_negative_mirna_rho": mir["rho"],
    "top_negative_mirna_fdr": mir["fdr"],
    "top_negative_mirna_name": mir["miRNA_name"],
    "top_negative_mirna_n": mir["n"],
    "tme_macrophage_rho": tme.loc["Macrophage", "rho"], "tme_CAF_rho": tme.loc["CAF", "rho"],
    "tme_endothelial_rho": tme.loc["Endothelial", "rho"], "tme_Tcell_rho": tme.loc["T cell", "rho"],
    "tcga_4block_R2": mm["var_r2"], "tcga_4block_adj_R2": mm["var_adj_r2"],
    "tcga_cscc_OS_HR": sv.loc["TCGA-CESC CSCC", "HR"], "tcga_cscc_OS_P": sv.loc["TCGA-CESC CSCC", "P"],
    "tcga_adc_OS_HR": sv.loc["TCGA-CESC ADC", "HR"], "tcga_adc_OS_P": sv.loc["TCGA-CESC ADC", "P"],
    "gse44001_DFS_HR_uni": dfs["HR_uni"], "gse44001_DFS_P_uni": dfs["P_uni"],
    "gse44001_DFS_HR_adj": dfs["HR_adj"], "gse44001_DFS_P_adj": dfs["P_adj"],
    "ind_spatial_depth_weighted_diff": sp["depth_weighted_diff"], "ind_spatial_ci_low": sp["ci_low"],
    "ind_spatial_ci_high": sp["ci_high"], "ind_spatial_full_slice_wls_epithelial_beta": sp["wls_epithelial_beta"],
    "ind_spatial_full_slice_wls_P": sp["wls_epithelial_p"],
    "ind_spatial_restricted_harmonic": rs["restricted_decile_harmonic"],
    "ind_spatial_restricted_ci_low": rs["restricted_ci_low"], "ind_spatial_restricted_ci_high": rs["restricted_ci_high"],
    "ind_spatial_restricted_ols_beta": rs["restricted_ols_depth_decile_fe_beta"],
    "ind_spatial_restricted_ols_P": rs["restricted_ols_p"],
    "criterion_i": "Fail (screen-negative; I2=90.1%, platform substitution reverses direction, LOO P=0.049-0.642)",
    "criterion_ii": "Fail (discovery k=1; extended P=0.149)",
    "criterion_iii": "Fail (GSE44001 adjusted DFS null; descriptive spatial estimates negative or near zero)",
    "criterion_iv": "Not testable with public data",
    "overall": "Negative worked example; fails all testable criteria (i)-(iii); not validated",
    "verdict": "Irreconcilably heterogeneous across CSCC cohorts; retained only as a negative worked example.",
}
audit = pd.concat([audit, pd.DataFrame([actr2])], ignore_index=True)
add_df("S31_NineGene_Audit", audit, width_max=60)
add_df("S42_NineGene_Bulk_Platform_LOO", pd.read_csv(os.path.join(ST, "v42_bulk_platform_loo_9genes.csv")))
add_df("S43_NineGene_ADC", pd.read_csv(os.path.join(ST, "v42_bulk_adc_9genes.csv")))
add_df("S44_NineGene_SingleCell_Summary", pd.read_csv(os.path.join(ST, "v42_single_cell_9genes_summary.csv")))
add_df("S45_NineGene_GSE168652", pd.read_csv(os.path.join(ST, "v42_single_cell_gse168652_9genes_by_celltype.csv")))
add_df("S46_NineGene_GSE171894", pd.read_csv(os.path.join(ST, "v42_single_cell_gse171894_donor_celltype_means.csv")))
add_df("S47_NineGene_Restricted_Spatial", pd.read_csv(os.path.join(ST, "v42_independent_spatial_restricted_9genes.csv")))
add_df("S48_NineGene_Window_Sensitivity", pd.read_csv(os.path.join(ST, "v43_epithelial_window_sensitivity.csv")), width_max=30)
add_df("S49_GSE44001_Adj_Sensitivity", pd.read_csv(os.path.join(ST, "v44_gse44001_adjustment_sensitivity.csv")), width_max=46)
zt_audit = pd.read_csv(os.path.join(ST, "v44_tcga_zero_time_audit.csv"))
zt_audit.insert(1, "record_type", "cohort_audit")
zt_sens = pd.read_csv(os.path.join(ST, "v44_tcga_zero_time_sensitivity.csv"))
zt_sens.insert(1, "record_type", "per_gene_sensitivity")
zt = pd.concat([zt_audit, zt_sens], ignore_index=True)
add_df("S50_TCGA_ZeroTime_Censoring", zt, width_max=34)
add_df("S51_TCGA_Adjusted_OS", pd.read_csv(os.path.join(ST, "v45_tcga_cscc_adjusted_os.csv")), width_max=30)

# ---------- S1: rebuilt survival tables consistent with the current manuscript ----------
sv = pd.read_csv(os.path.join(ST, "v41_tcga_survival_9genes.csv"))
s1_tcga = pd.DataFrame({
    "analysis_set": "A. TCGA-CESC overall survival (univariable)",
    "cohort": sv["cohort"].replace({"TCGA-CESC CSCC": "TCGA-CSCC", "TCGA-CESC ADC": "TCGA-ADC"}),
    "endpoint": sv["endpoint"],
    "gene": sv["gene"],
    "model": "univariable per SD",
    "adjustment": "none",
    "n": sv["n"], "events": sv["events"],
    "HR": sv["HR"], "CI_low": sv["CI_low"], "CI_high": sv["CI_high"], "P": sv["P"],
})
dfs = pd.read_csv(os.path.join(ST, "v41_gse44001_dfs_9genes.csv"))
s1_dfs_uni = pd.DataFrame({
    "analysis_set": "B. GSE44001 DFS (univariable)",
    "cohort": dfs["cohort"], "endpoint": "DFS", "gene": dfs["gene"],
    "model": "univariable per SD", "adjustment": "none",
    "n": dfs["n"], "events": dfs["events"],
    "HR": dfs["HR_uni"], "CI_low": dfs["CI_low_uni"], "CI_high": dfs["CI_high_uni"], "P": dfs["P_uni"],
})
s1_dfs_adj = pd.DataFrame({
    "analysis_set": "C. GSE44001 DFS (multivariable)",
    "cohort": dfs["cohort"], "endpoint": "DFS", "gene": dfs["gene"],
    "model": "multivariable per SD", "adjustment": "tumour diameter + stage",
    "n": dfs["n"], "events": dfs["events"],
    "HR": dfs["HR_adj"], "CI_low": dfs["CI_low_adj"], "CI_high": dfs["CI_high_adj"], "P": dfs["P_adj"],
})
tme_sv = pd.read_csv(os.path.join(ST, "v42_survival_ITGB1_TME_sensitivity.csv"))
label_map = {
    "none": ("univariable per SD", "none"),
    "CAF": ("single-score adjustment", "CAF"),
    "Macrophage": ("single-score adjustment", "Macrophage"),
    "Cytotoxic": ("single-score adjustment", "Cytotoxic"),
    "Tcell": ("single-score adjustment", "T-cell"),
    "Endothelial": ("single-score adjustment", "Endothelial"),
    "CAF_Macro_Cyto": ("combined adjustment", "CAF + Macrophage + Cytotoxic"),
}
s1_tme = pd.DataFrame({
    "analysis_set": "D. TCGA-CSCC ITGB1 overall survival TME sensitivity",
    "cohort": "TCGA-CSCC", "endpoint": "OS", "gene": "ITGB1",
    "model": [label_map[m][0] for m in tme_sv["model"]],
    "adjustment": [label_map[m][1] for m in tme_sv["model"]],
    "n": tme_sv["n"], "events": tme_sv["events"],
    "HR": tme_sv["HR"], "CI_low": tme_sv["CI_low"], "CI_high": tme_sv["CI_high"], "P": tme_sv["P"],
})
adj = pd.read_csv(os.path.join(ST, "v45_tcga_cscc_adjusted_os.csv"))
s1_adj_as = pd.DataFrame({
    "analysis_set": "E. TCGA-CSCC OS adjusted (age + stage)",
    "cohort": "TCGA-CSCC", "endpoint": "OS", "gene": adj["gene"],
    "model": "multivariable per SD", "adjustment": "age + stage (I-II vs III-IV)",
    "n": adj["n_age_stage"], "events": adj["events_age_stage"],
    "HR": adj["HR_age_stage"], "CI_low": adj["CI_low_age_stage"],
    "CI_high": adj["CI_high_age_stage"], "P": adj["P_age_stage"],
})
s1_adj_asg = pd.DataFrame({
    "analysis_set": "F. TCGA-CSCC OS adjusted (age + stage + grade)",
    "cohort": "TCGA-CSCC", "endpoint": "OS", "gene": adj["gene"],
    "model": "multivariable per SD", "adjustment": "age + stage (I-II vs III-IV) + grade (G1-G2 vs G3-G4)",
    "n": adj["n_age_stage_grade"], "events": adj["events_age_stage_grade"],
    "HR": adj["HR_age_stage_grade"], "CI_low": adj["CI_low_age_stage_grade"],
    "CI_high": adj["CI_high_age_stage_grade"], "P": adj["P_age_stage_grade"],
})
s1 = pd.concat([s1_tcga, s1_dfs_uni, s1_dfs_adj, s1_tme, s1_adj_as, s1_adj_asg], ignore_index=True)
add_df("S1_Survival", s1, width_max=44)

# ---------- README ----------
ws = wb.create_sheet("README", 0)
readme = [
 ["Supplementary Tables — cervical cancer macropinocytosis evidence-grading audit", ""],
 ["", ""],
 ["Criterion definitions", "Criteria applied uniformly to all nine screen-positive genes: (i) bulk CSCC direction concordant across cohorts, with nominal P < 0.05 after platform sensitivity and every leave-one-cohort-out drop; (ii) ADC measurable in both discovery cohorts (k = 2), with same direction and nominal P < 0.05 in discovery and extended sets; (iii) independent GSE44001 adjusted DFS P < 0.05; (iv) functional/pharmacological actionability, not testable with public data. Single-section spatial estimates are descriptive and are not criterion inputs. No candidate met (i)-(iii) together."],
 ["Bulk platform sensitivity matrix", "Discovery 93 tumour/50 normal; platform-sensitivity matrix 82/43 (GPL6244 18/5 replaces GPL201 29/12 where a GPL201 probe exists); GPL6244 was added as a fourth cohort for ITGB1, SLC38A7 and DHODH and as a third cohort for PARD6B (S42)."],
 ["Nine-gene extension tables", "S42 (nine-gene bulk CSCC platform sensitivity/LOO), S43 (nine-gene ADC discovery/extended), S44 (nine-gene single-cell summary), S45 (GSE168652 cell-type means), S46 (GSE171894 donor-level means), S47 (nine-gene restricted deciles 2-8 spatial estimates), S48 (restricted epithelial-window sensitivity for deciles 2-5, 2-6, 2-7, 2-8 and 3-8), S49 (GSE44001 adjustment-model sensitivity: primary diameter + stage, stage only and diameter > 0 subset), S50 (TCGA zero-time censoring audit and per-gene HR/P sensitivity), S51 (TCGA-CSCC overall-survival sensitivity adjusted for age + stage, and age + stage + grade, complete-case)."],
 ["Survival analysis sets", "TCGA-CESC survival follow-up was available for 270 patients (CSCC 227, ADC 43); 10 CSCC and 2 ADC records censored at time 0 were excluded, leaving 217 CSCC (54 OS events) and 41 ADC (10 OS events) informative. Complete-case TCGA-CSCC adjusted models included 205 patients (53 events) for age + stage and 184 (43 events) for age + stage + grade. GSE44001 primary adjustment includes 14 patients with diameter 0 (all censored without a DFS event; zero is likely a missing-value code) and 286 with diameter > 0."],
 ["Matched-control tests", "The 27-test family comprises 15 NNLS and 12 marker-module tests. With 50 matched controls per candidate, the smallest attainable two-sided empirical matched-control P value is 2/(50+1) = 0.0392 (the empirical matched-control floor; one-sided 1/51 = 0.0196); all five nominal tests attained this floor."],
 ["Code archive", "Zenodo: https://doi.org/10.5281/zenodo.25665980; GitHub: https://github.com/MiaoShengdi/cervical-cancer-macropinocytosis (repository authors Jinxin Wu, Shengdi Miao, Yang Liu). Scripts and source tables are included in the submission package."],
 ["", ""],
 ["Sheet", "Content"],
 ["S1_Survival", "Current survival models for the nine screen-positive genes plus ACTR2: TCGA-CSCC/ADC univariable overall survival; TCGA-CSCC overall survival adjusted for age + stage (n = 205; 53 events) and age + stage + grade (n = 184; 43 events); GSE44001 univariable and diameter+stage-adjusted disease-free survival; and TCGA-CSCC ITGB1 overall-survival sensitivity models adding each of five microenvironment scores separately or CAF + macrophage + cytotoxic scores jointly (n = 217; 54 events)."],
 ["S2_Weighting_Scheme_Ranges", "four weighting schemes and full ranges for ITGB1, ARPC1B, ACTR2, MPscore."],
 ["S3_MP110_Genes", "110-gene set definition."],
 ["S4_MPscore_LOO", "MPscore leave-one-out sensitivity."],
 ["S5_MPscore_Genes", "99 detected MPscore genes."],
 ["S6_Restricted_Epithelial", "all-spot vs restricted epithelial deciles 2-8 estimands, epithelial decile overlap diagnostics and focal-candidate restricted estimates (harmonic, restricted per-feature unweighted decile mean, depth-overlap WLS, decile-FE OLS)."],
 ["S7_Platform_Sensitivity", "platform sensitivity and leave-one-out results for focal candidates."],
 ["S9_Spatial_Enrichment", "Same-cohort GSE208654 spatial enrichment, descriptive only."],
 ["S11_Author_State_Summary", "Author-defined state summaries, descriptive only."],
 ["S12_Author_State_Tests", "Author-defined state tests, descriptive only."],
 ["S13_CAF_Correlations", "CAF correlations, descriptive only."],
 ["S15_Independent_Niche_Raw", "Uncalibrated independent-section neighbourhood summaries, audit only."],
 ["S16_MatchedControl_27Tests", "all 27 matched-control tests (15 NNLS + 12 marker-module) with raw two-sided P and BH q."],
 ["S17_MarkerModule_Niche", "Marker-module neighbourhood summaries."],
 ["S18_MarkerModule_Matched", "Marker-module matched controls."],
 ["S19_MarkerModule_Correlations", "Marker-module correlations."],
 ["S20_SpotMap_Niche", "Author-defined SpotMap neighbourhood summaries."],
 ["S21_Deconv_vs_SpotMap", "Deconvolution vs SpotMap comparison."],
 ["S22_SpotType_Means", "SpotType means."],
 ["S23_Matched_Controls", "Matched-control gene panels."],
 ["S25_NNLS_Simulation_Benchmark", "Per-compartment simulation benchmark; circular reference, descriptive only."],
 ["S26_MP110_CSCC_Bulk_Screen", "110-gene CSCC bulk screen (95 evaluable; six higher, three lower)."],
 ["S28_Multiplicity_Sensitivity", "independent-section 27-test family only (BH and Holm)."],
 ["S29_Module_Signed_MPscore", "Module and sign-oriented MPscore results."],
 ["S30_Analysis_Set_Accounting", "independent-section analysis-set accounting."],
 ["S31_NineGene_Audit", "wide nine-gene audit (plus ACTR2 negative worked example) with bulk platform/LOO, ADC, TCGA multi-omics/OS (pairwise-complete miRNA with BH across eligible miRNAs; top negative miRNA name and pairwise n), GSE44001 DFS, descriptive full-section and restricted spatial results, criterion i-iv decisions and verdict."],
 ["S32_NineGene_Spatial", "nine-gene independent-section depth-weighted, unweighted and full-slice epithelial-WLS estimates."],
 ["S33_Transcriptome_AllGenes", "all 55,099 genes exported from the independent section."],
 ["S34_MPscore_Distribution_Stats", "MPscore percentile and random-set specificity statistics."],
 ["S35_SpotType_Depth_Summary", "nCount and nFeature by SpotType (malignant n=4,914; normal n=2,621)."],
 ["S36_Restricted_Deciles", "epithelial decile counts, within-decile MPscore differences and harmonic weights."],
 ["S37_GSE44001_NineGene_DFS", "GSE44001 univariable and adjusted DFS for the nine genes plus ACTR2."],
 ["S38_Methylation_Probes", "HM450 probe annotation for the nine genes (163 annotated probes; 115 promoter probes)."],
 ["S39_TCGA_SCC_Markers_n250", "250 primary SCC marker-score correlations for nine genes plus ACTR2."],
 ["S40_MatchedControl_5Nominal", "the five raw two-sided P < 0.05 tests of the 27-test family."],
 ["S41_Platform_Cohorts", "per-cohort platform-sensitivity values."],
 ["S42_NineGene_Bulk_Platform_LOO", "nine-gene bulk CSCC platform sensitivity and leave-one-out meta-analysis."],
 ["S43_NineGene_ADC", "nine-gene ADC discovery and extended meta-analysis with gene-specific k."],
 ["S44_NineGene_SingleCell_Summary", "nine-gene descriptive single-cell summary."],
 ["S45_NineGene_GSE168652", "GSE168652 nine-gene cell-type means and tumour-normal differences."],
 ["S46_NineGene_GSE171894", "GSE171894 donor-level nine-gene cell-type means."],
 ["S47_NineGene_Restricted_Spatial", "nine-gene restricted epithelial deciles 2-8 harmonic bootstrap and decile-FE OLS estimates (descriptive; not a criterion input)."],
 ["S48_NineGene_Window_Sensitivity", "epithelial-window sensitivity for deciles 2-5, 2-6, 2-7, 2-8 and 3-8: harmonic estimate and 95% bootstrap CI, unweighted decile mean, and depth-adjusted decile-FE OLS (HC3) for nine genes, ACTR2 and MPscore."],
 ["S49_GSE44001_Adj_Sensitivity", "GSE44001 DFS adjustment sensitivity for nine genes plus ACTR2: primary (diameter + stage, n = 300; 14 diameter-0 patients all censored without a DFS event), stage only, and diameter > 0 subset (n = 286)."],
 ["S50_TCGA_ZeroTime_Censoring", "TCGA-CSCC and TCGA-ADC zero-time censoring audit (227/43 with follow-up; 10/2 zero-time censored; 217/41 informative; 54/10 events) and per-gene maximum absolute HR and P differences when zero-time records were retained."],
 ["S51_TCGA_Adjusted_OS", "TCGA-CSCC overall-survival sensitivity for nine genes plus ACTR2: complete-case Cox models adjusted for age + stage (n = 205; 53 events) and age + stage + grade (n = 184; 43 events), with per-SD HR, 95% CI and P. Treatment was not adjusted because radiotherapy records were missing or ambiguously coded."],
 ["", ""],
 ["Data sources", "GSE39001, GSE9750, GSE7803, GSE6473, GSE145372, GSE63514, GSE168652, GSE171894, GSE208654, GSE44001; TCGA-CESC; HPA; Science Data Bank DOI 10.57760/sciencedb.11624. No new human data."],
]
for r in readme:
    ws.append(r)
ws.column_dimensions["A"].width = 38; ws.column_dimensions["B"].width = 130
ws["A1"].font = Font(bold=True, size=12, color="1F4E79")
for row in ws.iter_rows(min_row=1, max_row=ws.max_row):
    ws.cell(row=row[0].row, column=2).alignment = Alignment(wrap_text=True, vertical="top")
ws.freeze_panes = "A2"

def key(s):
    if s == "README":
        return -1
    if s.startswith("S"):
        try: return int(s[1:].split("_")[0])
        except Exception: return 999
    return 998
wb._sheets = [wb[s] for s in sorted(wb.sheetnames, key=key)]
wb.save(DST)
print("saved", DST, len(wb.sheetnames), "sheets")
print(wb.sheetnames)