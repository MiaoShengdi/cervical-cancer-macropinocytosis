# -*- coding: utf-8 -*-
import os
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

root = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript"
src = os.path.join(root, "v39_high_density", "Supplementary_Tables_v39.xlsx")
dst = os.path.join(root, "v40_high_density", "Supplementary_Tables_v40.xlsx")
st = os.path.join(root, "v40_high_density", "source_tables")
wb = load_workbook(src)
assert len(wb.sheetnames) == 29

hfont = Font(name="Calibri", size=11, bold=True, color="000000")
hfill = PatternFill("solid", fgColor="DCE6F1")
halign = Alignment(horizontal="center", vertical="center", wrap_text=True)

def add_df_sheet(name, df, wrap_cols=()):
    ws = wb.create_sheet(title=name)
    ws.append(list(df.columns))
    for row in df.itertuples(index=False, name=None):
        ws.append(list(row))
    for c in range(1, len(df.columns)+1):
        cell = ws.cell(1,c); cell.font=hfont; cell.fill=hfill; cell.alignment=halign
    for r in range(2, ws.max_row+1):
        for c in range(1, len(df.columns)+1):
            ws.cell(r,c).alignment = Alignment(vertical="top" if c in wrap_cols else "center", wrap_text=(c in wrap_cols))
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = "A1:%s%d" % (get_column_letter(len(df.columns)), ws.max_row)
    for c in range(1, len(df.columns)+1):
        if c in wrap_cols:
            width = 48
        else:
            vals = [str(df.columns[c-1])] + [str(x) for x in df.iloc[:,c-1].tolist()[:200]]
            width = min(max(len(v) for v in vals)+2, 34)
        ws.column_dimensions[get_column_letter(c)].width = max(width, 10)
    return ws

# fix internal table numbers in S6 and S7
ws6 = wb["S6_MPscore_Epithelial"]
assert str(ws6.cell(1,1).value).startswith("Table S7.")
ws6.cell(1,1).value = str(ws6.cell(1,1).value).replace("Table S7.", "Table S6.", 1)
ws7 = wb["S7_Meta_Sensitivity"]
assert str(ws7.cell(1,1).value).startswith("Table S8.")
ws7.cell(1,1).value = str(ws7.cell(1,1).value).replace("Table S8.", "Table S7.", 1)

s29 = pd.read_csv(os.path.join(st, "v40_module_signed_mp_score.csv"))
s30 = pd.read_csv(os.path.join(st, "v40_analysis_set_accounting.csv"))
add_df_sheet("S29_Module_Signed_MPscore", s29, wrap_cols=(2, 3, 14))
add_df_sheet("S30_Analysis_Set_Accounting", s30, wrap_cols=(2, 4, 5))

# README
ws = wb["README"]
rows = {str(ws.cell(r,1).value): r for r in range(2, ws.max_row+1)}
assert "Supplementary Figures" in rows
ins = rows["Supplementary Figures"]
ws.insert_rows(ins, 2)
for off in range(2):
    rr = ins + off
    for c in range(1,4):
        cell = ws.cell(rr,c); sc = ws.cell(ins+2,c); cell._style = sc._style
new_items = [
 ("Table S29",
  "Functional-module and direction-signed MPscore sensitivity in the independent CSCC Stereo-seq section (99 detectable genes; modules A–F; promotes-only 84, inhibits-only 11, sign-oriented 95 genes excluding four context-dependent genes). Reports gene counts, depth-weighted malignant–normal differences with 2,000-bootstrap 95% CIs (seed 20261225), unweighted differences, WLS coefficients with the epithelial module or all six marker modules, and Spearman rho with the epithelial module. The unsigned score was +0.270 (0.197–0.344); the signal was driven by modules E (+0.356) and F (+0.254), only F remained positive after epithelial adjustment (+0.077, SE 0.032), and the sign-oriented score fell to +0.190 (−0.243 with epithelial adjustment). Module G (three miRNAs) was not detectable.",
  "Sheet: S29_Module_Signed_MPscore; standalone CSV: v40_module_signed_mp_score.csv"),
 ("Table S30",
  "Analysis-set accounting from the 110-gene panel to the independent-section matrices (11 rows): 110-gene panel; 1,170-gene request list (1,064 candidate markers plus 106 macropinocytosis genes with seven overlapping plus seven additional QC markers); 1,148 present request-list genes; 1,048 candidate markers present (1,046 non-ribosomal/mitochondrial); 660 filtered NNLS markers (215 in the 1,253-gene export matrix plus 445 in a separate external marker count matrix); 99 detectable MPscore genes; 96 leave-one-out genes; 105 unique matched controls from 150 pairs (ARPC1B and ACTR2 share 45); 1,253-gene export matrix (1,148 + 105); 445 separate external markers; 106 GSE208654 genes.",
  "Sheet: S30_Analysis_Set_Accounting; standalone CSV: v40_analysis_set_accounting.csv"),
]
for off, (a,b,c) in enumerate(new_items):
    rr = ins + off
    ws.cell(rr,1).value=a; ws.cell(rr,2).value=b; ws.cell(rr,3).value=c
    ws.cell(rr,2).alignment = Alignment(wrap_text=True, vertical="top")
    ws.cell(rr,3).alignment = Alignment(wrap_text=True, vertical="top")

rows = {str(ws.cell(r,1).value): r for r in range(2, ws.max_row+1)}
ws.cell(rows["Analysis code"], 2).value = (
 "The code snapshot is included in the submission package (code/), including v40 functional-module and direction-signed MPscore sensitivity and analysis-set accounting (build_v40_module_signed.py), v40 manuscript assembly (build_manuscript_v40.py, v40_content.py), v40 supplementary-table construction (build_v40_supp.py), v40 review-report construction (build_review_report_v40.py) and verification (verify_v40.py); retained v39 scripts include public single-cell figure construction (build_fig3_public_single_cell.py), epithelial-sensitivity figure construction (build_fig6_epithelial_sensitivity.py), main-figure construction (build_figures_v39.py), NNLS simulation benchmark (benchmark_nnls_v39.py), 110-gene CSCC screen, reproducibility map and multiplicity sensitivity tables (build_v39_new_tables.py), and independent-section recomputation scripts (run_extref_full.py, combine_multiplicity.py, 19_export_independent_spatial.R, build_v35_spatial_multiplicity.py). Full upstream pipelines are available from the corresponding author on reasonable request. No unverified repository URL is cited."
)
ws.cell(rows["Notes"], 2).value = (
 "Tables S1–S7, S9, S11–S14, S17, S19–S24 are unchanged in substance from v38; S6 and S7 internal titles were corrected to match their sheet numbers. Tables S8, S10, S14 and S24 include exploratory four-stage deconvolution using two in-house processed single-cell references that are not publicly deposited and are not used for candidate validation; Table S27 maps this limitation explicitly. Tables S15–S18 and S21–S22 use the public external reference built from GSE168652 and GSE171894 (660 filtered markers). Table S25 is a simulation benchmark of the custom NNLS from public reference profiles; it supports descriptive use only. Table S26 is a retrospective screen of all 110 genes in the CSCC bulk meta-analysis summary; Table S27 maps public reproducibility; Table S28 provides BH and Holm sensitivity for the spatial matched-control families. Table S29 reports functional-module and direction-signed MPscore sensitivity, showing that the unsigned mean mixes opposing annotations and modules with different epithelial dependence; Table S30 provides exact analysis-set accounting (110 panel → 1,170 request list → 1,148 present → 1,253 export matrix; 660 NNLS markers = 215 matrix + 445 separate external markers). Single-section and single-pair results are descriptive; candidate selection and grading criteria were post hoc and P values are exploratory. Spot-level P and q values remain in the supplement for audit transparency only and are not used as inferential evidence in the main text."
)
ws.cell(rows["Version"], 2).value = (
 "v40 (25 December 2026). Scientific-content revision: (i) decomposed MPscore into six detectable functional modules and direction-signed scores (Table S29), showing that the unsigned +0.270 was driven by modules E and F, that only module F remained positive after epithelial adjustment, and that sign-orienting reduced the estimate to +0.190; (ii) corrected all analysis-set accounting and Data Availability statements (Table S30: 1,170 request list = 1,064 markers + 106 macropinocytosis genes with 7 overlap + 7 additional QC markers; 1,253 export matrix = 1,148 present request genes + 105 unique matched controls; 660 NNLS markers = 215 matrix + 445 separate external markers); (iii) explained the negative random-gene null as a transcriptome-wide malignant–normal shift, not a zero-centred null; (iv) clarified computational reproducibility versus cross-dataset replication, softened 'transferable workflow' to a structured evidence-grading framework, added sixth analysis rule, corrected Figure 5 caption to spatial context, fixed 27-test table references (Tables S16 and S18), and corrected S6/S7 internal table titles; (v) updated Abstract (245 words), Simple Summary (171 words), Results, Discussion, Conclusions, Limitations, Methods, Data/Code Availability, Supplementary Materials, README and source tables."
)
wb.save(dst)
print("saved", dst)
print("sheets", len(wb.sheetnames))
print(wb.sheetnames[-3:])
