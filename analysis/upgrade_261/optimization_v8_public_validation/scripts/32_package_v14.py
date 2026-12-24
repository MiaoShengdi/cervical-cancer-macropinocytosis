# -*- coding: utf-8 -*-
# Build the v14 reproducibility package (extends the v13 package with depth-balanced
# sensitivity and reference-free marker-module analyses).
import os, shutil, zipfile

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
SRC13 = os.path.join(V8, 'v13_reproducibility')
PKG = os.path.join(V8, 'v14_reproducibility')
ZIP = os.path.join(V8, 'v14_reproducibility.zip')
IND = os.path.join(V8, 'results', 'spatial_independent_validation')
FIG14 = os.path.join(V8, 'results', 'figures_v14')
MAN = os.path.join(BASE, '08_manuscript', '宫颈癌巨胞饮课题_Biomolecules投稿稿_v14.docx')

if os.path.exists(PKG):
    shutil.rmtree(PKG)
shutil.copytree(SRC13, PKG)
os.makedirs(os.path.join(PKG, 'scripts'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'tables'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'figures'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'manuscript'), exist_ok=True)

for fn in ['29_export_marker_panel_counts.R', '30_spatial_robustness_v14.py',
           '31_figures_v14.R', '32_package_v14.py']:
    shutil.copy2(os.path.join(V8, 'scripts', fn), os.path.join(PKG, 'scripts', fn))
shutil.copy2(os.path.join(BASE, '08_manuscript', 'scripts', 'build_manuscript_v14.py'),
             os.path.join(PKG, 'scripts', 'build_manuscript_v14.py'))

# refresh derived independent-spatial tables and export files
for fn in sorted(os.listdir(IND)):
    if fn.endswith(('.csv', '.csv.gz', '.txt', '.mtx')) and fn not in ('ind_gene_summary.csv',):
        shutil.copy2(os.path.join(IND, fn), os.path.join(PKG, 'tables', fn))

for ext in ['png', 'pdf']:
    shutil.copy2(os.path.join(FIG14, 'FigV14_1_depth_marker_module_robustness.' + ext),
                 os.path.join(PKG, 'figures', 'FigV14_1_depth_marker_module_robustness.' + ext))
shutil.copy2(MAN, os.path.join(PKG, 'manuscript', 'manuscript_v14.docx'))

readme = '''# v14 reproducibility package — depth-balanced sensitivity and reference-free marker-module validation of the independent CSCC Stereo-seq section

## What changed relative to v13
1. **Depth-balanced sensitivity**: the independent section has a large depth difference between malignant (median 17,258 UMI) and normal (6,724 UMI) spots. Added overlap weighting from a logistic propensity model on log nCount and log nFeature (linear, quadratic and interaction terms), nCount-decile-stratified label permutation (500 draws), and a shared 5,000–15,000 UMI window analysis (scripts 30; Figure 14A; Results 3.12).
2. **Reference-free marker modules**: exported 14 additional lineage-marker counts (script 29), then computed macrophage, dendritic-cell, fibroblast/CAF, epithelial, T-cell and endothelial module scores (mean z-score), spot-level Spearman correlations, k = 6 neighbourhood module-score differences (1,000 permutations, BH across 24 candidate–module tests), and matched-control specificity across 12 tests (script 30; Figure 14B–F; Results 3.12).
3. **New Figure 14 and Results 3.12**; updated Abstract (EN 250 words; CN), Methods, Discussion, Limitations, Conclusions and Table 5. v14 manuscript: 14 figures, 5 tables, 34 references, bilingual title/abstract.

## Key v14 results (exact values in `tables/`)
### Depth-balanced malignant vs normal
- Covariate balance: unweighted absolute SMD 1.80 (log nCount) and 1.42 (log nFeature); after overlap weighting both absolute SMD < 0.01; effective n = 1,850 malignant and 1,410 normal spots; 3,580 spots had propensity 0.1–0.9.
- Overlap-weighted malignant − normal differences (95% bootstrap CI): ITGB1 −0.188 (−0.257 to −0.112); ARPC1B −0.468 (−0.545 to −0.386); ACTR2 −0.285 (−0.359 to −0.210); MPscore +0.270 (+0.196 to +0.342).
- nCount-decile-stratified permutation: ITGB1 −0.240, ARPC1B −0.364, ACTR2 −0.243 (all P = 0.002); MPscore +0.072 (P = 0.014).
- Shared 5,000–15,000 UMI window (1,668 malignant, 1,757 normal): ITGB1 −0.210, ARPC1B −0.126, ACTR2 −0.081 (all P ≤ 0.032); MPscore +0.391 (P = 0.002).
- Conclusion: depth adjustment does not create malignant candidate enrichment; all three candidates have negative point estimates under all three adjustments, whereas MPscore remains positive.

### Reference-free marker modules (all spots, n = 7,535)
- Spearman correlation: ARPC1B–Macrophage 0.196 (P = 3.7 × 10^-66), ARPC1B–DC 0.114 (P = 3.7 × 10^-23); ITGB1–Macrophage 0.040, ITGB1–DC 0.027, ITGB1–fibroblast/CAF 0.026, ITGB1–Epithelial 0.003; MPscore–Epithelial 0.357 (P = 1.9 × 10^-225), MPscore–fibroblast/CAF −0.079.
- k = 6 neighbourhood module-score difference (high vs low; BH q across 24 tests): ARPC1B–Macrophage +0.126 (P = 0.001, q = 0.002), ARPC1B–DC +0.079 (P = 0.001, q = 0.002); ITGB1–Macrophage +0.019 (q = 0.004), ITGB1–Epithelial +0.039 (q = 0.007), ITGB1–fibroblast/CAF −0.010 (not significant); ACTR2–Macrophage +0.058 (q = 0.002); MPscore–Epithelial +0.400 (q = 0.002), MPscore–fibroblast/CAF −0.117 (q = 0.002).
- Matched-control specificity (50 expression/detection-matched genes; BH across 12 tests): ARPC1B–Macrophage empirical P = 0.020, ARPC1B–DC P = 0.039, both q = 0.235 (not FDR-significant); ITGB1–Macrophage P = 0.529, ITGB1–Epithelial P = 0.961, ITGB1–fibroblast/CAF P = 1.000; ACTR2–Macrophage P = 0.216, q = 0.647.
- Module scores by author state: C6_like epithelial +0.526, macrophage −0.196, DC −0.100; C7_like epithelial +0.063, macrophage +0.053, DC −0.033; Normal epithelial −0.502, macrophage +0.107, DC +0.117.

## Interpretation boundaries
- ARPC1B has a reference-free macrophage/DC lineage-module context; matched-control specificity is nominal only and does not survive BH correction across 12 tests.
- ITGB1 is not supported as a fibroblast-niche gene by either deconvolution or reference-free fibroblast/CAF module analysis.
- MPscore is the only robust malignant/epithelial programme; it tracks epithelial neighbours and is higher in C6_like malignant spots.
- Depth-overlap weighting discards extreme-depth spots and module scores are sensitive to ambient RNA and mixed-cell spots; single section/one patient, no HSIL/ADC, no wet experiments.

## Files
- `manuscript/manuscript_v14.docx`: current submission manuscript (14 figures, 5 tables, 34 references, 250-word English abstract, bilingual title/abstract).
- `figures/FigV14_1_depth_marker_module_robustness.png/.pdf`: Figure 14.
- `figures/FigV12_1_independent_spatial_validation.png/.pdf`, `figures/FigV13_1_independent_author_states_external_ref.png/.pdf`: prior v12/v13 figures retained.
- `scripts/29_export_marker_panel_counts.R`: exports 14 additional lineage-marker counts from `spatial.rds`.
- `scripts/30_spatial_robustness_v14.py`: depth-overlap weighting, stratified/restricted sensitivity, marker-module correlations/neighbourhoods/matched controls.
- `scripts/31_figures_v14.R`: builds Figure 14.
- `scripts/32_package_v14.py`: rebuilds this package.
- `scripts/build_manuscript_v14.py`: v14 manuscript builder.
- `tables/ind_depth_*.csv`, `tables/ind_marker_module_*.csv/.csv.gz`, `tables/ind_marker_panel_*`: v14 derived tables.
- `README_v13.md`, `manuscript/manuscript_v13.docx`, `README_v12_history.md`, `manuscript/manuscript_v12_history.docx`: prior-package history.

## Reproduction note
Public raw data: Science Data Bank DOI 10.57760/sciencedb.11624. Processed `spatial.rds` (150 MB) and the selected count matrix are excluded for size; rerun scripts 18–31 in order (script 29 requires `spatial.rds`). Python 3.8, R 4.4.2; permutations use seed 20261224.
'''
open(os.path.join(PKG, 'README_v14.md'), 'w', encoding='utf-8', newline='\n').write(readme)

if os.path.exists(ZIP):
    os.remove(ZIP)
with zipfile.ZipFile(ZIP, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    for dp, dn, fn in os.walk(PKG):
        for f in fn:
            p = os.path.join(dp, f)
            z.write(p, os.path.relpath(p, PKG))
print('package files:', sum(len(fn) for _, _, fn in os.walk(PKG)))
print('zip:', ZIP, os.path.getsize(ZIP))