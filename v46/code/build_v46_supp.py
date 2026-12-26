# -*- coding: utf-8 -*-
"""Build Supplementary_Tables_v46.xlsx from the v45 workbook, replacing S34 and README."""
import os, shutil
import numpy as np
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript"
ROOT = os.path.join(BASE, "v46_high_density")
ST = os.path.join(ROOT, "source_tables")
SRC = os.path.join(ROOT, "Supplementary_Tables_v45.xlsx")
DST = os.path.join(ROOT, "Supplementary_Tables_v46.xlsx")
shutil.copyfile(SRC, DST)
wb = openpyxl.load_workbook(DST)

for s in ["S34_MPscore_Distribution_Stats", "README"]:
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

# ---------- S34: transcriptome-wide 99-gene null ----------
add_df("S34_MPscore_Distribution_Stats", pd.read_csv(os.path.join(ST, "v46_mp_distribution_stats.csv")), width_max=62)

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
 ["Random-set specificity (S34)", "The independent-section depth-weighted MPscore (+0.270) was compared with 500 random 99-gene sets drawn without replacement from the 13,805 non-macropinocytosis genes detected in >5% of spots. Null sets were drawn unmatched and matched on mean-expression decile (unique genes within each set; 10 deciles defined from the pooled gene mean-expression distribution; seed 20261225). Matched null mean +0.194 (SD 0.183), z = 0.42, upper-tail empirical P = 0.365; unmatched null mean +0.022 (SD 0.172), z = 1.44, P = 0.078. The depth-weighted score was not superior to expression-matched random 99-gene sets; the unweighted all-gene percentile (98.9th of 55,099; 95.5th of 13,895 expressed genes) is reported as a descriptive rank statistic only."],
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
 ["S33_Transcriptome_AllGenes", "all 55,099 genes exported from the independent section; columns include mean expression, detection, malignant-minus-normal difference and standardized difference (unweighted)."],
 ["S34_MPscore_Distribution_Stats", "MPscore distribution and transcriptome-wide random 99-gene null: unweighted percentiles across 55,099 genes and 13,895 expressed genes; observed depth-weighted difference (+0.270) versus 500 unmatched and 500 mean-expression-decile-matched random 99-gene sets from 13,805 non-macropinocytosis genes detected in >5% of spots (null mean, SD, z, upper-tail empirical P, random set size 99, pool n = 13,805)."],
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