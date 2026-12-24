# -*- coding: utf-8 -*-
# Supplementary Materials content (tables only); helpers loaded by build_supplement_v20.py.

p = doc.add_paragraph(style=STYLES['title'])
r = p.add_run('Supplementary Materials')
set_east_asia(r, '黑体')
p = doc.add_paragraph(style=STYLES['authors'])
r = p.add_run('Macropinocytosis-related ITGB1 and ARPC1B in cervical cancer: subtype-specific evidence, HSIL-anchored spatial mapping and orthogonal validation')
set_east_asia(r, '黑体')
p = doc.add_paragraph(style=STYLES['affil'])
p.add_run('Jinxin Wu, Shengdi Miao, Yong Liu and Yong Zhang*')
p = doc.add_paragraph(style=STYLES['affil'])
p.add_run('Health Science Center, Hunan Normal University, Changsha 410006, China; * Correspondence: thaddeus@hunnu.edu.cn')
p = doc.add_paragraph(style=STYLES['affil'])
p.add_run('This file describes the four Supplementary Tables provided in Supplementary_Tables_v20.xlsx. No Supplementary Figures are included.')
p.add_run(' ')
p.add_run('Table S4 is also provided as a standalone CSV file (Table_S4_MP110_gene_set.csv).')

add_heading('Supplementary Tables', 1)
add_body('The Excel workbook contains a README sheet and four result tables. Values are identical to the source result tables used for the main figures.', style='text_noindent')
for line in [
 'Table S1. Survival model diagnostics for TCGA-CSCC, TCGA-ADC and GSE44001, including univariable, multivariable, TME-adjusted, Firth-penalised and competing-risk estimates.',
 'Table S2. Depth-sensitivity analyses of the independent CSCC Stereo-seq section, including total-UMI normalisation, overlap weights, nCount-decile permutation and the common 5,000–15,000 UMI window.',
 'Table S3. Virtual-perturbation sensitivity analyses at 5,335 and 3,000 highly variable genes for ITGB1, ARPC1B and ACTR2.',
 'Table S4. The 110-gene macropinocytosis set (107 protein-coding genes and MIR103A1, MIR103A2 and MIR107): gene symbol, full name, functional module, effect on macropinocytosis, role in macropinocytosis and representative PMIDs.',
]:
    add_body(line, style='text_noindent')

os.makedirs(os.path.dirname(OUT), exist_ok=True)
doc.save(OUT)
print('Saved:', OUT)