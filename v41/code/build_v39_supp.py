# -*- coding: utf-8 -*-
import os, shutil
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

root = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript"
src = os.path.join(root, "v38_high_density", "Supplementary_Tables_v38.xlsx")
dst = os.path.join(root, "v39_high_density", "Supplementary_Tables_v39.xlsx")
st = os.path.join(root, "v39_high_density", "source_tables")
wb = load_workbook(src)
assert len(wb.sheetnames) == 25

hfont = Font(name="Calibri", size=11, bold=True, color="000000")
hfill = PatternFill("solid", fgColor="DCE6F1")
halign = Alignment(horizontal="center", vertical="center", wrap_text=True)

def add_df_sheet(name, df, index=None):
    ws = wb.create_sheet(title=name)
    ws.append(list(df.columns))
    for row in df.itertuples(index=False, name=None):
        ws.append(list(row))
    for c in range(1, len(df.columns)+1):
        cell = ws.cell(1,c); cell.font=hfont; cell.fill=hfill; cell.alignment=halign
    for r in range(2, ws.max_row+1):
        for c in range(1, len(df.columns)+1):
            ws.cell(r,c).alignment = Alignment(vertical="center")
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = "A1:%s%d" % (get_column_letter(len(df.columns)), ws.max_row)
    for c in range(1, len(df.columns)+1):
        vals = [str(df.columns[c-1])] + [str(x) for x in df.iloc[:,c-1].tolist()[:200]]
        width = min(max(len(v) for v in vals)+2, 42)
        ws.column_dimensions[get_column_letter(c)].width = max(width, 10)
    return ws

# S25 combined benchmark + summary
bench = pd.read_csv(os.path.join(st, "v39_NNLS_simulation_benchmark.csv"))
summ = pd.read_csv(os.path.join(st, "v39_NNLS_simulation_summary.csv"))
ws = add_df_sheet("S25_NNLS_Simulation_Benchmark", bench)
ws.auto_filter.ref = "A1:G%d" % (len(bench)+1)
start_col = len(bench.columns) + 2
for j, col in enumerate(summ.columns):
    c0 = start_col + j
    ws.cell(1, c0, col)
    ws.cell(2, c0, summ.iloc[0][col])
for j in range(len(summ.columns)):
    c0 = start_col + j
    cell = ws.cell(1, c0); cell.font=hfont; cell.fill=hfill; cell.alignment=halign
    ws.column_dimensions[get_column_letter(c0)].width = max(len(str(summ.columns[j]))+2, 12)
    ws.cell(2, c0).alignment = Alignment(vertical="center")
# freeze panes works fine
# S26, S27, S28
s26 = pd.read_csv(os.path.join(st, "v39_MP110_CSCC_bulk_screen.csv"))
s27 = pd.read_csv(os.path.join(st, "v39_reproducibility_map.csv"))
s28 = pd.read_csv(os.path.join(st, "v39_multiplicity_sensitivity.csv"))
add_df_sheet("S26_MP110_CSCC_Bulk_Screen", s26)
add_df_sheet("S27_Reproducibility_Map", s27)
add_df_sheet("S28_Multiplicity_Sensitivity", s28)

# README
ws = wb["README"]
# locate rows by column A
rows = {str(ws.cell(r,1).value): r for r in range(2, ws.max_row+1)}
# insert 4 rows before Supplementary Figures
ins = rows["Supplementary Figures"]
ws.insert_rows(ins, 4)
# copy style from Supplementary Figures row
src_row = ins + 4
for off in range(4):
    rr = ins + off
    for c in range(1,4):
        cell = ws.cell(rr,c)
        sc = ws.cell(src_row,c)
        cell._style = sc._style
new_items = [
 ("Table S25",
  "NNLS simulation benchmark of the custom marker-constrained NNLS: 1,000 synthetic spots generated from the public external reference pseudobulk profiles (9 compartments, 660 filtered markers, Dirichlet(0.35) weights, empirical library sizes, multinomial counts, log1p(CP10K) scaling, seed 20261225). Per-compartment Pearson r 0.626–0.904 (mean 0.783), MAE 0.048–0.094 (mean 0.070), mean total-variation distance 0.316 (median 0.297; 95th percentile 0.574). Supports descriptive use only, not ground-truth validation.",
  "Sheet: S25_NNLS_Simulation_Benchmark; standalone CSVs: v39_NNLS_simulation_benchmark.csv, v39_NNLS_simulation_summary.csv"),
 ("Table S26",
  "110-gene CSCC bulk meta-analysis screen: 110 rows (95 evaluable genes with k ≥ 2; q110 BH across 95 evaluable genes). Six higher (GSK3B, ARPC1B, PIK3CA, ITGB1, SLC38A7, ARPC5; ranks 1–6), three lower (PARD6B, CTNNB1, DHODH), 86 not significant, 15 not evaluable. Only two focal candidates (ARPC1B rank 2, ITGB1 rank 4) are among the nine screen-positive genes (six higher, three lower); ACTR2 was null (q110 = 0.923). Candidate selection was therefore post hoc from the full panel, not from screen positivity.",
  "Sheet: S26_MP110_CSCC_Bulk_Screen; standalone CSV: v39_MP110_CSCC_bulk_screen.csv"),
 ("Table S27",
  "Layer-by-layer public reproducibility map (11 layers): manuscript item, data inputs, public reproducibility, role in audit and whether the layer supports a candidate claim. All bulk, TCGA, single-cell, protein, independent-section, benchmark and derived tables are fully public; the four-stage GSE208654 mapping is partial because two in-house single-cell references are not publicly deposited; no candidate or pathway conclusion depends on that layer; no external repository DOI is asserted.",
  "Sheet: S27_Reproducibility_Map; standalone CSV: v39_reproducibility_map.csv"),
 ("Table S28",
  "BH versus Holm multiplicity sensitivity for the 24-test four-stage, 27-test independent-section and combined 51-test spatial matched-control families: minimum raw P = 0.0392; 7/24, 5/27 and 12/51 raw P < 0.05; minimum BH q = 0.134, 0.212 and 0.167; no BH-significant test; minimum Holm P = 1.00; no Holm-significant test. Confirms that the absence of spatial matched-control signals is robust to dependence.",
  "Sheet: S28_Multiplicity_Sensitivity; standalone CSV: v39_multiplicity_sensitivity.csv"),
]
for off, (a,b,c) in enumerate(new_items):
    rr = ins + off
    ws.cell(rr,1).value=a; ws.cell(rr,2).value=b; ws.cell(rr,3).value=c
    ws.cell(rr,2).alignment = Alignment(wrap_text=True, vertical="top")
    ws.cell(rr,3).alignment = Alignment(wrap_text=True, vertical="top")

rows = {str(ws.cell(r,1).value): r for r in range(2, ws.max_row+1)}
ws.cell(rows["Supplementary Figures"], 2).value = (
 "Supplementary Figure S1: four-stage same-cohort GSE208654 spatial mapping (MPscore/ARPC1B maps and mean spot composition), shown as contextual description only because the single-cell references and spatial sections share the GSE208654 cohort and two in-house references are not publicly deposited; no candidate or pathway conclusion relies on this layer. Files: figures_supp/Supplementary_Figure_S1.png and .pdf."
)
ws.cell(rows["Supplementary Figures"], 3).value = "figures_supp/Supplementary_Figure_S1.png; .pdf"

# update S10 joint q wording to match S28
def set_desc(row_key, old, new):
    r = rows[row_key]
    v = ws.cell(r,2).value
    if old in v:
        ws.cell(r,2).value = v.replace(old, new)
set_desc("Table S10", "minimum joint q = 0.154 (Holm 1.00)", "minimum joint q = 0.167 (Holm 1.00; Table S28)")

ws.cell(rows["Analysis code"], 2).value = (
 "The code snapshot is included in the submission package (code/), including v39 public single-cell figure construction (build_fig3_public_single_cell.py), epithelial-sensitivity figure construction (build_fig6_epithelial_sensitivity.py), v39 main-figure construction with Fig5 re-paneled and Supplementary Figure S1 separated (build_figures_v39.py), v39 manuscript assembly (build_manuscript_v39.py, v39_content.py), v39 supplementary-table construction (build_v39_supp.py), v39 NNLS simulation benchmark (benchmark_nnls_v39.py), v39 110-gene CSCC screen, reproducibility map and multiplicity sensitivity tables (build_v39_new_tables.py), v39 review-report construction (build_review_report_v39.py), v38 independent-section recomputation scripts retained in code/ (run_extref_full.py, combine_multiplicity.py), the independent-section control-gene export script (19_export_independent_spatial.R), the four-stage control-selection and reselection scripts (10_spatial_negative_controls.py, 10_spatial_negative_controls_mp110excluded.py, build_v35_fourstage_tables.py), independent-section recomputation and spatial multiplicity scripts (build_v35_spatial_multiplicity.py), and full verification (verify_v39.py). Full upstream pipelines are available from the corresponding author on reasonable request. No unverified repository URL is cited."
)
ws.cell(rows["Analysis code"], 3).value = (
 "Code snapshot in code/; the two in-house processed single-cell references are not redistributable; all independent-section NNLS, neighbourhood, matched-control and benchmark results use the public external reference."
)
ws.cell(rows["Notes"], 2).value = (
 "Tables S1–S7, S9, S11–S14, S17, S19–S24 are unchanged in substance from v38. Tables S8, S10, S14 and S24 include exploratory four-stage deconvolution using two in-house processed single-cell references that are not publicly deposited and are not used for candidate validation; Table S27 maps this limitation explicitly. Tables S15–S18 and S21–S22 use the public external reference built from GSE168652 and GSE171894 (660 filtered markers). Table S25 is a simulation benchmark of the custom NNLS from public reference profiles; it supports descriptive use only. Table S26 is a retrospective screen of all 110 genes in the CSCC bulk meta-analysis summary; Table S27 maps public reproducibility; Table S28 provides BH and Holm sensitivity for the spatial matched-control families. Single-section and single-pair results are descriptive; candidate selection and grading criteria were post hoc and P values are exploratory. Spot-level P and q values remain in the supplement for audit transparency only and are not used as inferential evidence in the main text."
)
ws.cell(rows["Version"], 2).value = (
 "v39 (25 December 2026). Fair-reviewer revision: (i) added 110-gene CSCC bulk meta-analysis screen (Table S26) and clarified that only two of the three focal candidates (ARPC1B and ITGB1) are among the nine screen-positive genes (six higher, three lower) while ACTR2 was null; (ii) added a 1,000-spot simulation benchmark of the custom marker-constrained NNLS (Table S25) and reframed absolute fractions as descriptive; (iii) moved four-stage same-cohort GSE208654 mapping from main Figure 5 to Supplementary Figure S1 and added a layer-by-layer public reproducibility map (Table S27); (iv) added BH versus Holm sensitivity for the 24-, 27- and 51-test spatial matched-control families (Table S28); (v) compressed repetitive caveats in Results, Discussion, Conclusions, Methods and Supplementary Materials by about 15% while adding the new evidence; (vi) re-paneled Figure 5 to three independent-section panels (A–C) and added Supplementary Figure S1 caption; (vii) updated Data Availability, Code Availability, Table 1, Table 2 note, README and version text."
)
print("README rows", ws.max_row)
wb.save(dst)
print("saved", dst)
print("sheets", len(load_workbook(dst, read_only=True).sheetnames), load_workbook(dst, read_only=True).sheetnames)
