# -*- coding: utf-8 -*-
import os
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Font, Alignment, PatternFill

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
RES = os.path.join(BASE, r'optimization_v8_public_validation\results')
OUT = os.path.join(BASE, r'08_manuscript\v19_argument_only\Supplementary_Tables_v19.xlsx')

def read(rel):
    return pd.read_csv(os.path.join(RES, rel))

# S1 survival
s1 = read(r'survival_robustness\table_survival_robustness_v8.csv')

# S2 depth sensitivity
d1 = read(r'spatial_independent_validation\ind_depth_overlap_weighting.csv'); d1.insert(0, 'analysis', 'overlap_weighting')
d2 = read(r'spatial_independent_validation\ind_depth_stratified_permutation.csv'); d2.insert(0, 'analysis', 'nCount_decile_permutation')
d3 = read(r'spatial_independent_validation\ind_depth_restricted_5k15k.csv'); d3.insert(0, 'analysis', 'common_window_5k_15k')
s2 = pd.concat([d1, d2, d3], ignore_index=True, sort=False)

# S3 perturbation sensitivity
parts3 = []
for rel, net in [
    (os.path.join(BASE, r'02_virtual_perturbation\results\SCC_main5000_perturbation_summary.csv'), 'SCC_5335_HVG_main'),
    (os.path.join(BASE, r'02_virtual_perturbation\results\ADC_main5000_perturbation_summary.csv'), 'ADC_5335_HVG_main'),
    (os.path.join(BASE, r'02_virtual_perturbation\results\SCC_sens3000_perturbation_summary.csv'), 'SCC_3000_HVG_sensitivity'),
    (os.path.join(BASE, r'02_virtual_perturbation\results\ADC_sens3000_perturbation_summary.csv'), 'ADC_3000_HVG_sensitivity'),
]:
    d = pd.read_csv(rel); d.insert(0, 'network', net); parts3.append(d)
s3 = pd.concat(parts3, ignore_index=True, sort=False)

with pd.ExcelWriter(OUT, engine='openpyxl') as xw:
    pd.DataFrame({
        'File': ['Supplementary_Tables_v19.xlsx'],
        'Contents': ['S1 Survival robustness; S2 Independent-section depth sensitivity; S3 Perturbation sensitivity.'],
        'Note': ['All tables are derived from public datasets or unpublished companion-study processed resources. P values are exploratory and not adjusted for the full set of analyses across project versions.'],
    }).to_excel(xw, sheet_name='README', index=False)
    s1.to_excel(xw, sheet_name='S1_Survival', index=False)
    s2.to_excel(xw, sheet_name='S2_Depth', index=False)
    s3.to_excel(xw, sheet_name='S3_Perturbation', index=False)

wb = load_workbook(OUT)
header_fill = PatternFill('solid', fgColor='DCE6F1')
for ws in wb.worksheets:
    ws.freeze_panes = 'A2'
    for cell in ws[1]:
        cell.font = Font(bold=True, size=10)
        cell.fill = header_fill
        cell.alignment = Alignment(wrap_text=True, vertical='center')
    widths = {}
    for row in ws.iter_rows(min_row=1, max_row=min(ws.max_row, 80)):
        for c in row:
            v = '' if c.value is None else str(c.value)
            widths[c.column_letter] = max(widths.get(c.column_letter, 10), min(55, len(v) + 2))
    for col, w in widths.items():
        ws.column_dimensions[col].width = w
    if ws.max_row > 1:
        ws.auto_filter.ref = ws.dimensions
wb.save(OUT)
print('Saved:', OUT)
print('Sheets:', wb.sheetnames)