# -*- coding: utf-8 -*-
# Build the v16 reproducibility package (extends v15 with external scRNA validation
# of C6_like/C7_like state signatures in GSE168652 and GSE171894 epithelial cells).
import os, shutil, zipfile

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
SRC15 = os.path.join(V8, 'v15_reproducibility')
PKG = os.path.join(V8, 'v16_reproducibility')
ZIP = os.path.join(V8, 'v16_reproducibility.zip')
STATE = os.path.join(V8, 'results', 'state_signature_validation')
FIG16 = os.path.join(V8, 'results', 'figures_v16')
MAN = os.path.join(BASE, '08_manuscript', '宫颈癌巨胞饮课题_Biomolecules投稿稿_v16.docx')

if os.path.exists(PKG):
    shutil.rmtree(PKG)
shutil.copytree(SRC15, PKG)
os.makedirs(os.path.join(PKG, 'scripts'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'tables'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'figures'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'manuscript'), exist_ok=True)

for fn in ['37_external_state_scRNA_v16.py', '38_figures_v16.R', '39_package_v16.py']:
    shutil.copy2(os.path.join(V8, 'scripts', fn), os.path.join(PKG, 'scripts', fn))
shutil.copy2(os.path.join(BASE, '08_manuscript', 'scripts', 'build_manuscript_v16.py'),
             os.path.join(PKG, 'scripts', 'build_manuscript_v16.py'))

for fn in sorted(os.listdir(STATE)):
    if fn.startswith('ext_state_') and fn.endswith(('.csv', '.csv.gz', '.txt', '.log')):
        shutil.copy2(os.path.join(STATE, fn), os.path.join(PKG, 'tables', fn))

for ext in ['png', 'pdf']:
    shutil.copy2(os.path.join(FIG16, 'FigV16_1_external_scRNA_state_signature.' + ext),
                 os.path.join(PKG, 'figures', 'FigV16_1_external_scRNA_state_signature.' + ext))
shutil.copy2(MAN, os.path.join(PKG, 'manuscript', 'manuscript_v16.docx'))

readme = '''# v16 reproducibility package — external epithelial single-cell validation of C6_like/C7_like state signatures

## What changed relative to v15
1. **External scRNA re-analysis**: re-parsed raw GSE168652 (10x; one CSCC tumour + adjacent normal) and GSE171894 (BD Rhapsody; four CSCC tumours) matrices for all 100 C6_like and 100 C7_like signature genes plus ITGB1/ARPC1B/ACTR2, epithelial and macrophage markers. Fixed marker-score cell labels from script 04 were reused; only Epithelial-labelled cells were retained. Each cell was total-UMI normalised (CP10K, log1p); genes were z-scored within each dataset across epithelial cells (script 37).
2. **Analyses**: GSE168652 tumor vs normal epithelial comparison (descriptive, one patient pair); pooled tumor epithelial Spearman and partial Spearman correlations controlling macrophage marker score and log UMI; GSE171894 per-donor correlations; C7-dominant vs C6-dominant tertile contrast (scripts 37–38; Figure 16; Results 3.14).
3. **New Figure 16 and Results 3.14**; updated title, bilingual abstract (English 250 words), Methods 2.11, Discussion, Limitations, Conclusions and Table 5. v16 manuscript: 16 figures, 5 tables, 34 references.

## Key v16 results (exact values in `tables/ext_state_*`)
### Cohort coverage
- GSE168652 epithelial: 2,266 tumour + 192 normal cells; 99/100 C6 and 99/100 C7 signature genes covered.
- GSE171894 epithelial after total-UMI >=500 filter: 1,739 cells from four tumours (692/272/240/535); 97/100 C6 and 97/100 C7 genes covered.

### GSE168652 tumour vs normal epithelium (descriptive; one patient pair)
- C6_like mean 0.053 vs −0.627 (diff +0.680; Mann–Whitney P = 4.15 × 10^-117).
- C7_like 0.006 vs −0.066 (+0.072; P = 1.86 × 10^-9).
- C7-minus-C6 −0.048 vs +0.561 (−0.608; P = 4.44 × 10^-108).
- ARPC1B 1.049 vs 0.215 (+0.834; P = 8.76 × 10^-48); ACTR2 0.758 vs 0.509 (+0.250; P = 1.69 × 10^-7); ITGB1 1.052 vs 1.092 (−0.041; P = 0.110).

### Pooled tumour epithelial correlations (Spearman rho; partial rho controls macrophage score and log UMI)
- GSE168652 (n = 2,266): C7–ARPC1B 0.159 (P = 2.41 × 10^-14; partial 0.098, P = 3.33 × 10^-6); C6–ARPC1B −0.117 (partial −0.181); C7-minus-C6–ARPC1B 0.175 (partial 0.178); C7–ITGB1 0.040 (P = 0.060; partial 0.031, P = 0.142); C6–ITGB1 0.0005 (P = 0.980; partial −0.025).
- GSE171894 (n = 1,739): C7–ARPC1B 0.239 (P = 4.92 × 10^-24; partial 0.198, P = 6.99 × 10^-17); C6–ARPC1B 0.181 (partial 0.137); C7-minus-C6–ARPC1B 0.003 (partial 0.018); C7–ITGB1 0.192 (partial 0.123); C6–ITGB1 0.082 (partial 0.005, P = 0.833); C7-minus-C6–ITGB1 0.049 (partial 0.073).
- C7_like–ARPC1B is the only continuous association replicated in both external cohorts and after technical adjustment.
- Per-donor C7-minus-C6–ARPC1B in GSE171894: +0.098 (P = 0.010), −0.011 (P = 0.863), −0.198 (P = 0.002), −0.001 (P = 0.986); direction inconsistent.
- Tertile C7-dominant vs C6-dominant ARPC1B: GSE168652 tumour +0.255 (P < 0.001); GSE171894 +0.175 (P = 0.021), +0.015 (P = 0.793), −0.489 (P = 0.0057), +0.016 (P = 0.921).

## Interpretation boundaries
- C7_like–ARPC1B/immune context is the only externally reproducible state-axis component; it is moderate (rho 0.16–0.24), not strong.
- The C6_like–ITGB1 inverse relationship seen in bulk TCGA/GSE44001 did not replicate in epithelial scRNA and should not be described as cell-intrinsic.
- C7-dominant vs C6-dominant ARPC1B contrast is not consistent across GSE171894 donors; state labels remain author-derived from one section.
- Cell-level P values are pseudoreplicated (GSE168652 one patient pair; GSE171894 four donors); no donor-level inferential test is claimed.
- C7_like signature contains interferon/chemokine/HLA genes, so ambient immune transcripts or doublets could inflate epithelial C7 scores; partial macrophage-score and UMI adjustment reduces but does not eliminate this concern.
- No wet experiments were performed.

## Files
- `manuscript/manuscript_v16.docx`: current submission manuscript (16 figures, 5 tables, 34 references, 250-word English abstract, bilingual title/abstract).
- `figures/FigV16_1_external_scRNA_state_signature.png/.pdf`: Figure 16.
- `scripts/37_external_state_scRNA_v16.py`: external scRNA parsing, normalisation, scoring, correlations and donor-level analyses.
- `scripts/38_figures_v16.R`: builds Figure 16.
- `scripts/39_package_v16.py`: rebuilds this package.
- `scripts/build_manuscript_v16.py`: v16 manuscript builder.
- `tables/ext_state_signature_coverage.csv`, `tables/ext_state_summary_by_sample.csv`, `tables/ext_state_gse168652_tumor_vs_normal.csv`, `tables/ext_state_correlations_by_sample.csv`, `tables/ext_state_correlations_pooled_tumor.csv`, `tables/ext_state_correlations_gse171894_by_donor.csv`, `tables/ext_state_tertile_contrast.csv`, `tables/ext_state_epithelial_cells.csv.gz`, `tables/ext_state_scRNA_run.log`: v16 derived tables/log.
- Prior v15/v14/v13/v12 history: `README_v15.md`, `README_v14.md`, `README_v13.md`, `README_v12_history.md`, `manuscript/manuscript_v15.docx`, etc.

## Reproduction note
Inputs: GSE168652 `Tumor`/`Normal` 10x matrices (`data/geo_scRNA/GSE168652/`) and GSE171894 four BD Rhapsody txt.gz files (`data/geo_scRNA/GSE171894/`), plus `results/public_scRNA/public_scRNA_cells.csv.gz` (fixed cell-type labels) and `results/state_signature_validation/state_signature_top_genes.csv`. Raw public data are not redistributed in this package and are available under GEO accessions GSE168652 and GSE171894. Run scripts 37 → 38 in order. Python 3.8, R 4.4.2.
'''
open(os.path.join(PKG, 'README_v16.md'), 'w', encoding='utf-8', newline='\n').write(readme)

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