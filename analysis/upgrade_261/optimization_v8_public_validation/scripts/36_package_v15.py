# -*- coding: utf-8 -*-
# Build the v15 reproducibility package (extends v14 with exploratory bulk mapping
# of independent-section C6_like/C7_like malignant-state signatures).
import os, shutil, zipfile

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
SRC14 = os.path.join(V8, 'v14_reproducibility')
PKG = os.path.join(V8, 'v15_reproducibility')
ZIP = os.path.join(V8, 'v15_reproducibility.zip')
STATE = os.path.join(V8, 'results', 'state_signature_validation')
FIG15 = os.path.join(V8, 'results', 'figures_v15')
MAN = os.path.join(BASE, '08_manuscript', '宫颈癌巨胞饮课题_Biomolecules投稿稿_v15.docx')

if os.path.exists(PKG):
    shutil.rmtree(PKG)
shutil.copytree(SRC14, PKG)
os.makedirs(os.path.join(PKG, 'scripts'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'tables'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'figures'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'manuscript'), exist_ok=True)

for fn in ['33_state_signature_bulk_v15.R', '34_state_signature_gse44001.R',
           '35_figures_v15.R', '36_package_v15.py']:
    shutil.copy2(os.path.join(V8, 'scripts', fn), os.path.join(PKG, 'scripts', fn))
shutil.copy2(os.path.join(BASE, '08_manuscript', 'scripts', 'build_manuscript_v15.py'),
             os.path.join(PKG, 'scripts', 'build_manuscript_v15.py'))

# v15 derived tables (small CSV/TSV only; no large GEO series matrices)
for fn in sorted(os.listdir(STATE)):
    if fn.endswith(('.csv', '.tsv', '.txt')):
        shutil.copy2(os.path.join(STATE, fn), os.path.join(PKG, 'tables', fn))

for ext in ['png', 'pdf']:
    shutil.copy2(os.path.join(FIG15, 'FigV15_1_state_signature_bulk.' + ext),
                 os.path.join(PKG, 'figures', 'FigV15_1_state_signature_bulk.' + ext))
shutil.copy2(MAN, os.path.join(PKG, 'manuscript', 'manuscript_v15.docx'))

readme = '''# v15 reproducibility package — exploratory bulk mapping of independent-section C6_like/C7_like malignant-state signatures

## What changed relative to v14
1. **State signatures from the independent CSCC section**: pseudobulk log1p(CPM) profiles of author-annotated C6_like (2,174 spots) and C7_like (2,740 spots) from the single independent Stereo-seq section; top 100 genes per state (TCGA-present, max logCPM > 1.5, max detection > 0.20, |diff| > 0.50, excluding RP/MT/HB/IG/MALAT1/NEAT1) (script 33; `tables/state_signature_top_genes.csv`).
2. **TCGA-CESC and GSE44001 projection**: mean gene-wise z-score signatures (C6, C7, C6−C7); CSCC vs ADC comparison; CSCC correlations with TME scores and candidate z-scores; multivariable Cox models adjusted for age, stage and grade; GSE44001 correlations and DFS Cox models adjusted for binary stage and diameter (scripts 33–34; Figure 15; Results 3.13).
3. **New Figure 15 and Results 3.13**; updated title, bilingual abstract (English 249 words), Methods 2.10, Discussion, Limitations, Conclusions, Table 5. v15 manuscript: 15 figures, 5 tables, 34 references.

## Key v15 results (exact values in `tables/`)
### Signature derivation
- C6_like top genes: epithelial differentiation/cornification/alarmin (S100A8, SPRR1B, AKR1B10, SPRR3, FGFBP1, FABP5, SLURP1, S100A9, STX3, CYP2C18).
- C7_like top genes: interferon/chemokine/antigen presentation (UBD, VNN1, CXCL9, CXCL10, S100B, NOS2, SECTM1, CXCL11, SAA1, HLA-DQA1, IDO1, HLA-DRB1).
- TCGA coverage 100/100 per signature; GSE44001 coverage 97/100 per signature.

### TCGA-CESC
- CSCC vs ADC (227 vs 43): C6 mean 0.097 vs −0.388 (Wilcoxon P = 1.76 × 10^-12); C7 0.040 vs −0.166 (P = 0.00277); C6−C7 0.057 vs −0.222 (P = 0.00299).
- CSCC correlations (n = 227): C7–TME_Tcell rho 0.871 (P = 2.0 × 10^-71), C7–TME_Cytotoxic 0.760, C7–TME_Macrophage 0.662, C7–ARPC1B 0.277 (P = 2.3 × 10^-5); C6–ITGB1 −0.266 (P = 4.9 × 10^-5), C6–ARPC1B −0.182 (P = 0.006); C6−C7–ARPC1B −0.333 (P = 2.9 × 10^-7), C6−C7–TME_Tcell −0.721, C6−C7–TME_Macrophage −0.535; C6–CAF −0.062 (P = 0.354), C7–CAF 0.075 (P = 0.263).
- Multivariable Cox (n = 217; adjusted for age, stage, grade): C6 OS HR 0.698 (95% CI 0.510–0.955; P = 0.0248), DSS 0.675 (P = 0.0303), PFS 0.687 (P = 0.0159), DFS 0.668 (P = 0.138); C7 OS 0.714 (0.549–0.929; P = 0.0122), DSS 0.641 (P = 0.0044), PFS 0.704 (P = 0.0134), DFS 0.917 (P = 0.721); C6−C7 OS 1.112 (P = 0.470), DSS 1.190 (P = 0.315), PFS 1.075 (P = 0.639), DFS 0.851 (P = 0.545).

### GSE44001 (n = 300; 38 DFS events)
- Correlations: C7–ARPC1B rho 0.284 (P = 5.86 × 10^-7; q = 5.27 × 10^-6); C7–ACTR2 0.170 (q = 0.00927); C6–ITGB1 −0.164 (q = 0.00991); C6−C7–ITGB1 −0.214 (q = 0.000822); C6−C7–ARPC1B −0.147 (q = 0.0191); C6–ARPC1B 0.040 (P = 0.492).
- DFS multivariable Cox (stage_high and diameter): C6 HR 0.986 (0.726–1.340; P = 0.930); C7 0.896 (0.642–1.250; P = 0.518); C6−C7 1.061 (0.766–1.471; P = 0.722). Univariable also null (all P ≥ 0.500).
- Note: the first GSE44001 Cox run used the multi-level Stage variable and gave a convergence warning because IA2 had zero events; the final script uses binary stage_high (IB2/IIA vs IA2/IB1) plus diameter and was rerun cleanly.

## Interpretation boundaries
- C6/C7 signatures were derived from one section and one patient; they are descriptive author-state labels, not independently validated cell states.
- C7_like is highly collinear with T-cell/cytotoxic infiltration (rho 0.760–0.871), so its TCGA survival association cannot be interpreted as an independent prognostic effect; C6−C7 was not prognostic.
- GSE44001 reproduced candidate-context correlations (C7–ARPC1B; C6–ITGB1) but not DFS associations; no state signature is a validated prognostic biomarker.
- TCGA ADC had only 43 tumours; state-signature Cox models were not Firth-penalised, did not include competing risks, and proportional hazards were not separately tested.
- No wet experiments were performed.

## Files
- `manuscript/manuscript_v15.docx`: current submission manuscript (15 figures, 5 tables, 34 references, 249-word English abstract, bilingual title/abstract).
- `figures/FigV15_1_state_signature_bulk.png/.pdf`: Figure 15.
- `scripts/33_state_signature_bulk_v15.R`: derives C6/C7 signatures and runs TCGA-CESC analyses.
- `scripts/34_state_signature_gse44001.R`: maps GPL14951 probes, scores signatures and runs GSE44001 analyses.
- `scripts/35_figures_v15.R`: builds Figure 15.
- `scripts/36_package_v15.py`: rebuilds this package.
- `scripts/build_manuscript_v15.py`: v15 manuscript builder.
- `tables/state_signature_top_genes.csv`, `tables/tcga_state_*.csv`, `tables/gse44001_state_*.csv`, `tables/GPL14951_probe_symbol.csv`: v15 derived tables.
- Prior v14/v13/v12 history: `README_v14.md`, `README_v13.md`, `README_v12_history.md`, `manuscript/manuscript_v14.docx`, etc.

## Reproduction note
Inputs: independent section `spatial.rds` (Science Data Bank DOI 10.57760/sciencedb.11624; not redistributed, ~150 MB), TCGA-CESC expression RDS (`04_downstream_chain/data/TCGA_CESC_expr_log2.rds`) and clinical table (`results/survival_robustness/TCGA_CESC_survival_merged_v8.csv`), GSE44001 series matrix and GPL14951 family SOFT (not redistributed; ~2.4 GB uncompressed). Run scripts 33 → 34 → 35 in order. Python 3.8, R 4.4.2. TCGA/GSE44001 raw data are public under the accessions in the manuscript.
'''
open(os.path.join(PKG, 'README_v15.md'), 'w', encoding='utf-8', newline='\n').write(readme)

if os.path.exists(ZIP):
    os.remove(ZIP)
with zipfile.ZipFile(ZIP, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    for dp, dn, fn in os.walk(PKG):
        for f in fn:
            p = os.path.join(dp, f)
            z.write(p, os.path.relpath(p, PKG))
print('package files:', sum(len(fn) for _, _, fn in os.walk(PKG)))
print('zip:', ZIP, os.path.getsize(ZIP))
print('manuscript:', MAN, os.path.getsize(MAN))