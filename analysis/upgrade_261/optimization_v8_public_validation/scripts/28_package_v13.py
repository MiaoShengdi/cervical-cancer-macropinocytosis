# -*- coding: utf-8 -*-
# Build the v13 reproducibility package (extends the v12 package with the v13 corrections/analyses).
import os, shutil, zipfile

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
SRC12 = os.path.join(V8, 'v12_reproducibility')
PKG = os.path.join(V8, 'v13_reproducibility')
ZIP = os.path.join(V8, 'v13_reproducibility.zip')
IND = os.path.join(V8, 'results', 'spatial_independent_validation')
FIG12 = os.path.join(V8, 'results', 'figures_v12')
FIG13 = os.path.join(V8, 'results', 'figures_v13')
MAN = os.path.join(BASE, '08_manuscript', '宫颈癌巨胞饮课题_Biomolecules投稿稿_v13.docx')

if os.path.exists(PKG):
    shutil.rmtree(PKG)
shutil.copytree(SRC12, PKG)
# archive prior manuscript / readme inside the package
old_man = os.path.join(PKG, 'manuscript', 'manuscript_v12.docx')
if os.path.exists(old_man):
    os.rename(old_man, os.path.join(PKG, 'manuscript', 'manuscript_v12_history.docx'))
old_readme = os.path.join(PKG, 'README_v12.md')
if os.path.exists(old_readme):
    os.rename(old_readme, os.path.join(PKG, 'README_v12_history.md'))

os.makedirs(os.path.join(PKG, 'scripts'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'tables'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'figures'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'manuscript'), exist_ok=True)

for fn in ['23_export_independent_metadata.R', '24_export_external_marker_counts.R',
           '25_author_ecosystem.py', '26_external_ref_independent.py',
           '27_figures_v13.R', '28_package_v13.py',
           '20_independent_spatial_validation.py', '21_figures_v12.R']:
    shutil.copy2(os.path.join(V8, 'scripts', fn), os.path.join(PKG, 'scripts', fn))
for fn in ['build_manuscript_v13.py', 'update_v13_results.py']:
    shutil.copy2(os.path.join(BASE, '08_manuscript', 'scripts', fn), os.path.join(PKG, 'scripts', fn))

# refresh all derived independent-spatial tables (v13 versions overwrite v12 files)
for fn in sorted(os.listdir(IND)):
    if fn.endswith(('.csv', '.csv.gz', '.txt')) and fn not in ('ind_gene_summary.csv',):
        shutil.copy2(os.path.join(IND, fn), os.path.join(PKG, 'tables', fn))

for ext in ['png', 'pdf']:
    shutil.copy2(os.path.join(FIG12, 'FigV12_1_independent_spatial_validation.' + ext),
                 os.path.join(PKG, 'figures', 'FigV12_1_independent_spatial_validation.' + ext))
    shutil.copy2(os.path.join(FIG13, 'FigV13_1_independent_author_states_external_ref.' + ext),
                 os.path.join(PKG, 'figures', 'FigV13_1_independent_author_states_external_ref.' + ext))
shutil.copy2(MAN, os.path.join(PKG, 'manuscript', 'manuscript_v13.docx'))

readme = '''# v13 reproducibility package — independent CSCC Stereo-seq validation, total-UMI correction, author ecosystem states and external-reference sensitivity

## What changed relative to v12
1. **Normalisation correction**: independent-section counts are now log1p(CP10K)-normalised using total UMI per spot (nCount_RNA) instead of the sum of the selected marker/control gene subset. This changed malignant-versus-normal candidate differences materially; all v12-derived numbers, Figure 12, Table 5, Abstract, Discussion, Limitations and Conclusions were updated.
2. **Author ecosystem analysis**: added the published SpotType2 malignant states (C6_like vs C7_like vs Normal), CAF_MMP11 neighbourhood scores and Community_* annotations (scripts 23 and 25; Figure 13A–D; Results 3.11).
3. **External scRNA-reference sensitivity for the independent section**: added 445 external marker counts not already present in the selected matrix and re-ran 9-compartment NNLS, SpotMap QC, k = 6 neighbourhood and matched-control tests with the external-only reference (660 filtered markers; scripts 24 and 26; Figure 13E,F).
4. **New Figure 13 and Results 3.11**; updated Methods, Discussion, Limitations, Conclusions, Table 5 and Data Availability. v13 manuscript: 13 figures, 5 tables, 34 references, 249-word English abstract, bilingual title/abstract.

## Key v13 results (exact values in `tables/`)
### Same-cohort reference (total-UMI normalisation)
- Mean NNLS fractions: Epithelial 0.512, Fibroblast 0.148, SMC 0.128, Macrophage 0.081, Endothelial 0.047, B/Plasma 0.042, T cell 0.024, Mast 0.015, Neutrophil 0.003.
- SpotMap QC Spearman rho: Epithelial 0.619, Fibroblast 0.540, Macrophage 0.159, Endothelial 0.211, B/Plasma 0.276, T cell −0.027 (poor).
- Malignant vs Normal (mean z): ITGB1 −0.064 vs 0.121 (P = 0.998); ARPC1B −0.025 vs 0.048 (P = 0.794); ACTR2 0.000 vs 0.000 (P = 0.008, |difference| < 0.001); MPscore 0.195 vs −0.365 (P = 5.59 × 10^-107). Only MPscore is higher in malignant spots.
- SpotMap mean z: ITGB1 highest in Fibroblast (0.224) vs Squamous (−0.063); ARPC1B highest in DC (0.932), Macrophage (0.634), B (0.531) vs Fibroblast (−0.144) and Squamous (−0.032); MPscore positive in Squamous (0.140) and Macrophage (0.151), negative in Fibroblast (−0.349), Endothelial (−0.480), CD4.T (−0.695).
- ITGB1 (detected 1,738 vs undetected 5,797): Fibroblast −0.007 (0.142 vs 0.149; permutation P = 0.013, q = 0.016); Macrophage +0.006 (P = 0.001, q = 0.001); Epithelial +0.015 (P = 0.023, q = 0.027). Matched controls: Fibroblast observed −0.007 vs control mean −0.038 (95% −0.056 to −0.016), one-sided P = 0.020 greater, two-sided P = 1.000; Epithelial +0.015 vs +0.088 (one-sided P = 0.039 less, two-sided 0.980); Macrophage two-sided P = 0.196. SpotMap: Fibroblast −0.006 (P = 0.427), Squamous +0.030 (P = 0.008).
- ARPC1B (top 1,885 vs bottom 2,453): Fibroblast −0.024 (0.159 vs 0.183; P = 0.001, q = 0.001); Macrophage +0.039 (0.102 vs 0.063; P = 0.001, q = 0.001); Epithelial −0.028 (P = 0.001). Matched controls: Macrophage +0.039 vs control mean +0.004 (95% −0.007 to 0.030), 0/50 controls >= observed, empirical P = 0.020 greater and two-sided, BH q = 0.147 across 15 tests; Fibroblast two-sided P = 0.706; Epithelial P = 0.804. SpotMap: Fibroblast −0.063 (P = 0.001), Macrophage +0.019 (P = 0.001), Squamous +0.034 (P = 0.005).
- ACTR2: Macrophage +0.020 (P = 0.001) but matched-control P = 0.118, q = 0.441.
- MPscore: Epithelial +0.114 (0.549 vs 0.435; P = 0.001), Fibroblast −0.054; SpotMap Squamous +0.234, Fibroblast −0.127, Macrophage +0.009 (P = 0.011).

### Author states and CAF_MMP11 (tumour spots; n = 1,969 with score)
- C6_like (n = 2,174), C7_like (n = 2,740), Normal (n = 2,621). CAF_MMP11 neighbourhood score: C6_like 0.271 vs C7_like 0.183 vs Normal 0.171 (C6 vs C7 P = 2.11 × 10^-40).
- C6_like vs C7_like: ARPC1B −0.145 vs 0.069 (C6−C7 = −0.214; P = 1.76 × 10^-18, q = 5.29 × 10^-18); MPscore 0.262 vs 0.141 (+0.121; P = 6.98 × 10^-7, q = 1.74 × 10^-6); ITGB1 P = 0.070; ACTR2 P = 0.422.
- Spearman rho with CAF_MMP11 neighbourhood in tumour spots: ITGB1 0.057 (P = 0.012), ARPC1B 0.074 (P = 0.001), ACTR2 0.097 (P = 1.5 × 10^-5), MPscore 0.155 (P = 4.2 × 10^-12); <=2.4% rank variance.

### External-only scRNA reference (GSE168652 + GSE171894; 660 filtered markers)
- Mean fractions: Epithelial 0.469, Fibroblast 0.216, Macrophage 0.067, B/Plasma 0.110, Endothelial 0.020, Mast 0.083, Neutrophil 0.029, SMC 0.003, T cell 0.003.
- SpotMap QC rho: Epithelial 0.766, Fibroblast 0.588, Macrophage 0.175, Endothelial 0.150, B/Plasma 0.230, T cell 0.006. Agreement with primary: Epithelial 0.706, Fibroblast 0.743, Macrophage 0.585; SMC 0.028 (fraction 0.128 to 0.003), T cell 0.233.
- External-ref niche: ARPC1B–Macrophage +0.047 (P = 0.001, q = 0.001); ITGB1–Fibroblast −0.020 (P = 0.003); MPscore–Epithelial +0.211 (P = 0.001).
- External-ref matched controls: ARPC1B–Macrophage +0.047 vs control mean +0.009 (95% −0.008 to 0.037), empirical P = 0.020 greater/two-sided, q = 0.176; ITGB1–Fibroblast −0.020 vs −0.088 (one-sided P = 0.039 greater, two-sided 0.980); ACTR2–Macrophage P = 0.118, q = 0.529.

## Interpretation boundaries
- Total-UMI normalisation removed the apparent malignant enrichment of ARPC1B and ACTR2 seen under selected-gene library-size normalisation; only MPscore remained higher in malignant spots.
- ARPC1B is enriched in myeloid/DC labels and its high spots are nominally macrophage-adjacent beyond matched controls; the direction replicates with an external scRNA reference, but no matched-control association survives FDR (q = 0.147 primary, 0.176 external).
- ITGB1 is highest on average in Fibroblast-labelled spots but ITGB1-detected spots are not fibroblast-enriched; they are only less fibroblast-depleted than expression-matched controls. This is not fibroblast attraction.
- ARPC1B is higher in C7_like than C6_like malignant spots, whereas MPscore is higher in CAF_MMP11-rich C6_like spots; CAF neighbourhood correlations are weak.
- Single section/one patient; no HSIL or ADC; SMC and T-cell fractions are reference-dependent; author states are descriptive annotations from the same section.

## Files
- `manuscript/manuscript_v13.docx`: current submission manuscript (13 figures, 5 tables, 34 references, 249-word English abstract, bilingual title/abstract).
- `figures/FigV12_1_independent_spatial_validation.png/.pdf`: updated Figure 12.
- `figures/FigV13_1_independent_author_states_external_ref.png/.pdf`: Figure 13.
- `scripts/20_independent_spatial_validation.py`: primary independent-section analysis with total-UMI normalisation.
- `scripts/21_figures_v12.R`, `scripts/27_figures_v13.R`: Figures 12 and 13.
- `scripts/23_export_independent_metadata.R`, `scripts/25_author_ecosystem.py`: author SpotType2/CAF_MMP11 analyses.
- `scripts/24_export_external_marker_counts.R`, `scripts/26_external_ref_independent.py`: external-reference sensitivity.
- `scripts/28_package_v13.py`: rebuilds this package.
- `scripts/build_manuscript_v13.py`, `scripts/update_v13_results.py`: v13 manuscript build and Results replacement audit trail.
- `tables/ind_*.csv`, `tables/ind_*.csv.gz`, `tables/ind_*.txt`: all v13 derived tables (old v12 tables overwritten where names collide).
- Prior package files (`README_v12_history.md`, `manuscript/manuscript_v12_history.docx`) document the v12 version.

## Reproduction note
Public raw data: Science Data Bank DOI 10.57760/sciencedb.11624. Processed `spatial.rds` (150 MB) and intermediate count matrices are excluded for size; run `download_spatial_parallel.py`, then scripts 18–27 in order. Python 3.8, R 4.4.2; permutations use seed 20261224.
'''
open(os.path.join(PKG, 'README_v13.md'), 'w', encoding='utf-8', newline='\n').write(readme)

if os.path.exists(ZIP):
    os.remove(ZIP)
with zipfile.ZipFile(ZIP, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    for dp, dn, fn in os.walk(PKG):
        for f in fn:
            p = os.path.join(dp, f)
            z.write(p, os.path.relpath(p, PKG))
print('package files:', sum(len(fn) for _, _, fn in os.walk(PKG)))
print('zip:', ZIP, os.path.getsize(ZIP))