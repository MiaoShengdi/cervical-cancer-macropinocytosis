# -*- coding: utf-8 -*-
"""Build Supplementary Table S4 (110-gene macropinocytosis set) and append it to the v20 workbook."""
import csv, os
from openpyxl import load_workbook
from openpyxl.styles import Font, Alignment, PatternFill

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
SCRIPTS = os.path.join(BASE, '08_manuscript', 'scripts')
OUTDIR = os.path.join(BASE, '08_manuscript', 'v20_high_density')
ANNOT = os.path.join(SCRIPTS, 'mp110_gene_annotation.tsv')
GENELIST = os.path.join(BASE, r'optimization_v5_hic\inputs\MP110_genes.txt')
CSV_OUT = os.path.join(OUTDIR, 'Table_S4_MP110_gene_set.csv')
XLSX = os.path.join(OUTDIR, 'Supplementary_Tables_v20.xlsx')

with open(ANNOT, encoding='utf-8') as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
genes = [x.strip() for x in open(GENELIST, encoding='utf-8') if x.strip()]
assert len(rows) == 110, len(rows)
assert [r['symbol'] for r in rows] == genes, 'Order or symbol mismatch vs MP110_genes.txt'
assert all(r['gene_name'] and r['role_in_macropinocytosis'] and r['supporting_pmid'] for r in rows)

headers = ['No.', 'Gene symbol', 'Gene name', 'Functional module', 'Effect on macropinocytosis',
           'Role in macropinocytosis', 'Supporting reference (PMID)']
out_rows = []
for i, r in enumerate(rows, 1):
    out_rows.append([i, r['symbol'], r['gene_name'], r['functional_module'], r['effect'],
                     r['role_in_macropinocytosis'], r['supporting_pmid']])

with open(CSV_OUT, 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f)
    w.writerow(headers)
    w.writerows(out_rows)
print('Saved CSV:', CSV_OUT)

wb = load_workbook(XLSX)
if 'S4_MP110_Genes' in wb.sheetnames:
    del wb['S4_MP110_Genes']
ws = wb.create_sheet('S4_MP110_Genes')
ws.append(headers)
for row in out_rows:
    ws.append(row)

header_fill = PatternFill('solid', fgColor='DCE6F1')
for cell in ws[1]:
    cell.font = Font(bold=True, size=10)
    cell.fill = header_fill
    cell.alignment = Alignment(wrap_text=True, vertical='center', horizontal='center')
for row in ws.iter_rows(min_row=2, max_row=ws.max_row):
    for cell in row:
        cell.alignment = Alignment(wrap_text=True, vertical='top')
        cell.font = Font(size=10)
ws.freeze_panes = 'A2'
ws.auto_filter.ref = ws.dimensions
widths = {'A': 6, 'B': 13, 'C': 43, 'D': 36, 'E': 18, 'F': 62, 'G': 22}
for col, width in widths.items():
    ws.column_dimensions[col].width = width
for r in range(2, ws.max_row + 1):
    ws.row_dimensions[r].height = 45

readme = wb['README']
readme['B2'] = 'S1 Survival robustness; S2 Independent-section depth sensitivity; S3 Perturbation sensitivity; S4 110-gene macropinocytosis set with functional annotation.'
readme['C2'] = ('All tables are derived from public datasets or unpublished companion-study processed resources. '
                'S4 lists the complete 110-gene set (107 protein-coding genes and MIR103A1, MIR103A2 and MIR107) with module, effect, role and representative PMIDs. '
                'P values are exploratory and not adjusted for the full set of analyses across project versions.')
wb.save(XLSX)
print('Saved workbook:', XLSX)
print('Sheets:', wb.sheetnames)