# -*- coding: utf-8 -*-
# Build the v17 reproducibility package (extends v16 with four-stage spatial
# scoring of C6_like/C7_like state signatures in GSE208654).
import os, shutil, zipfile

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
SRC16 = os.path.join(V8, 'v16_reproducibility')
PKG = os.path.join(V8, 'v17_reproducibility')
ZIP = os.path.join(V8, 'v17_reproducibility.zip')
STATE = os.path.join(V8, 'results', 'spatial_state_validation')
FIG17 = os.path.join(V8, 'results', 'figures_v17')
MAN = os.path.join(BASE, '08_manuscript', '宫颈癌巨胞饮课题_Biomolecules投稿稿_v17.docx')

if os.path.exists(PKG):
    shutil.rmtree(PKG)
shutil.copytree(SRC16, PKG)
for sub in ['scripts', 'tables', 'figures', 'manuscript']:
    os.makedirs(os.path.join(PKG, sub), exist_ok=True)

for fn in ['40_spatial_state_signature_v17.py', '41_figures_v17.R', '42_package_v17.py']:
    shutil.copy2(os.path.join(V8, 'scripts', fn), os.path.join(PKG, 'scripts', fn))
shutil.copy2(os.path.join(BASE, '08_manuscript', 'scripts', 'build_manuscript_v17.py'),
             os.path.join(PKG, 'scripts', 'build_manuscript_v17.py'))

for fn in sorted(os.listdir(STATE)):
    if fn.startswith('spatial_state_') and fn.endswith(('.csv', '.csv.gz', '.log')):
        shutil.copy2(os.path.join(STATE, fn), os.path.join(PKG, 'tables', fn))

for ext in ['png', 'pdf']:
    shutil.copy2(os.path.join(FIG17, 'FigV17_1_spatial_state_signature.' + ext),
                 os.path.join(PKG, 'figures', 'FigV17_1_spatial_state_signature.' + ext))
shutil.copy2(MAN, os.path.join(PKG, 'manuscript', 'manuscript_v17.docx'))

readme = '''# v17 reproducibility package — four-stage spatial scoring of C6_like/C7_like state signatures in GSE208654

## What changed relative to v16
1. **Four-stage spatial scoring**: re-parsed raw GSE208654 Visium v1 matrices (Normal 1,054, HSIL 579, CSCC 1,757, ADC 1,593 spots; 4,983 total) for 98/100 C6_like and 99/100 C7_like signature genes plus ITGB1/ARPC1B/ACTR2. Each spot was total-UMI normalised (CP10K, log1p); each signature gene was z-scored across all 4,983 spots; C6/C7 scores were mean z-scores; C7-minus-C6 was the difference (script 40, Figure 17, Results 3.15, Methods 2.12).
2. **Analyses**: descriptive stage comparisons (Kruskal–Wallis and pairwise Mann–Whitney with BH; linear depth-residualised scores); spot-level Spearman correlations with candidates; rank-based partial correlations controlling macrophage marker score + log UMI, TME composition + log UMI, or all covariates; top-versus-bottom quartile contrasts; spatial maps.
3. **New Figure 17 and Results 3.15**; updated bilingual abstract (English 250 words), Methods 2.12, Discussion (4.1 and 4.2), Limitations, Conclusions and Table 5. v17 manuscript: 17 figures, 5 tables, 34 references.

## Key v17 results (exact values in `tables/spatial_state_*`)
### Coverage and stage distribution
- Every section: 98/100 C6_like and 99/100 C7_like genes covered; all three candidates present.
- Mean C6_like: HSIL 0.275, CSCC 0.277, Normal −0.201, ADC −0.273 (Kruskal–Wallis P < 1 × 10^-300; pairwise q < 0.001 except HSIL vs CSCC q = 0.227).
- Mean C7_like: CSCC 0.383, HSIL −0.129, Normal −0.205, ADC −0.239 (all pairwise q < 0.001).
- Mean C7-minus-C6: HSIL −0.404, Normal −0.004, CSCC 0.105, ADC 0.033.
- Depth-residualised scores preserved the rank order (C6_like: HSIL 0.310 > CSCC 0.183 > ADC −0.130 > Normal −0.279; C7_like: CSCC 0.264 > ADC −0.059 > HSIL −0.085 > Normal −0.304), but one section per stage and ADC depth remain confounders.

### Unadjusted spot-level candidate correlations (Spearman rho)
- C7_like–ARPC1B: HSIL 0.503, ADC 0.414, CSCC 0.263, Normal 0.149 (all BH q ≤ 2 × 10^-6).
- C7_like–ITGB1: 0.191–0.590; C7_like–ACTR2: 0.097–0.387.
- C6_like–ITGB1: HSIL 0.177, ADC 0.287, CSCC 0.048 (q = 0.059), Normal 0.045 (q = 0.167).
- C6_like–ARPC1B: HSIL 0.299, ADC 0.312, Normal 0.174, CSCC −0.013.

### Composition and depth adjustment (primary: macrophage marker score + log UMI)
- C7_like tracked macrophage marker score (rho 0.429–0.721), CAF (0.263–0.760), T-cell score (0.231–0.648) and log UMI (0.490–0.856); C6_like tracked epithelial score (0.455–0.633) and log UMI (0.526–0.651).
- C7_like–ARPC1B partial rho: HSIL 0.154 (q < 0.001), CSCC 0.054 (q = 0.046), Normal 0.025 (q = 0.422), ADC −0.041 (q = 0.101).
- C7_like–ITGB1 partial rho: HSIL 0.166, CSCC 0.017, Normal 0.121, ADC −0.034.
- C6_like–ITGB1 partial rho: HSIL −0.109, CSCC −0.052, Normal −0.006, ADC −0.010.
- TME-composition + log UMI adjustment gave the same attenuation (C7_like–ARPC1B partial rho: Normal 0.048, HSIL 0.174, CSCC 0.088, ADC −0.045).
- Top-quartile C7_like spots had higher ARPC1B (+0.213 to +0.868) and higher macrophage marker scores (+0.485 to +1.085; all q < 0.001).

## Interpretation boundaries
- These are same-cohort GSE208654 analyses (one section per stage), not independent validation; spot-level P values treat spots as independent.
- The spatial C7_like–ARPC1B coupling in CSCC and ADC is largely explained by myeloid abundance and sequencing depth; only a weak residual association remains in HSIL.
- The bulk C6_like–ITGB1 inverse relation is absent at spatial spot level and in external epithelial scRNA; C6_like instead tracks epithelial score and depth.
- Cross-stage differences are confounded by section and sequencing depth; depth-residualised sensitivity supports the direction but cannot remove section-level confounding.
- No wet experiments were performed.

## Files
- `manuscript/manuscript_v17.docx`: current submission manuscript (17 figures, 5 tables, 34 references, 250-word English abstract, bilingual title/abstract).
- `figures/FigV17_1_spatial_state_signature.png/.pdf`: Figure 17.
- `scripts/40_spatial_state_signature_v17.py`: GSE208654 raw matrix parsing, scoring, stage tests, correlations, partial correlations and quartile contrasts.
- `scripts/41_figures_v17.R`: builds Figure 17.
- `scripts/42_package_v17.py`: rebuilds this package.
- `scripts/build_manuscript_v17.py`: v17 manuscript builder.
- `tables/spatial_state_scores_v17.csv.gz`: spot-level scores, candidate expression, coordinates and deconvolution proportions.
- `tables/spatial_state_coverage.csv`, `spatial_state_stage_summary.csv`, `spatial_state_stage_tests.csv`, `spatial_state_candidate_correlations.csv`, `spatial_state_tme_correlations.csv`, `spatial_state_partial_correlations.csv`, `spatial_state_pooled_correlations.csv`, `spatial_state_quartile_contrasts.csv`, `spatial_state_run.log`: v17 derived tables/log.
- Prior v16/v15/v14/v13/v12 history: `README_v16.md`, `README_v15.md`, `README_v14.md`, `README_v13.md`, `README_v12_history.md`, `manuscript/manuscript_v16.docx`, etc.

## Reproduction note
Inputs: raw GSE208654 Visium v1 features/barcodes/matrix files (`optimization_v7_orthogonal/data/spatial/raw/`), `results/spatial_deconv_four_stage/spatial_deconv_proportions.csv.gz` (QC spots, coordinates and deconvolution proportions), and `results/state_signature_validation/state_signature_top_genes.csv`. Raw public data are not redistributed in this package and are available under GEO accession GSE208654. Run scripts 40 → 41 in order. Python 3.8 (numpy, pandas, scipy), R 4.4.2 (ggplot2, patchwork, dplyr, tidyr).
'''
open(os.path.join(PKG, 'README_v17.md'), 'w', encoding='utf-8', newline='\n').write(readme)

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