# -*- coding: utf-8 -*-
# Build the v12 reproducibility package.
import os, shutil, zipfile

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
SRC11 = os.path.join(V8, 'v11_reproducibility')
PKG = os.path.join(V8, 'v12_reproducibility')
ZIP = os.path.join(V8, 'v12_reproducibility.zip')
IND = os.path.join(V8, 'results', 'spatial_independent_validation')
FIG12 = os.path.join(V8, 'results', 'figures_v12')
MAN = os.path.join(BASE, '08_manuscript', '宫颈癌巨胞饮课题_Biomolecules投稿稿_v12.docx')

if os.path.exists(PKG):
    shutil.rmtree(PKG)
shutil.copytree(SRC11, PKG)
# retain v11 README as history
os.rename(os.path.join(PKG, 'README_v11.md'), os.path.join(PKG, 'README_v11_history.md'))

os.makedirs(os.path.join(PKG, 'scripts'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'tables'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'figures'), exist_ok=True)
os.makedirs(os.path.join(PKG, 'manuscript'), exist_ok=True)

for fn in ['18_prepare_independent_genes.py', '19_export_independent_spatial.R',
           '20_independent_spatial_validation.py', '21_figures_v12.R',
           '22_package_v12.py']:
    shutil.copy2(os.path.join(V8, 'scripts', fn), os.path.join(PKG, 'scripts', fn))

for fn in ['build_manuscript_v12.py', 'make_v12.py']:
    shutil.copy2(os.path.join(BASE, '08_manuscript', 'scripts', fn), os.path.join(PKG, 'scripts', fn))

for fn in sorted(os.listdir(IND)):
    if fn.endswith(('.csv', '.csv.gz', '.txt')) and fn not in ('ind_gene_summary.csv',):
        shutil.copy2(os.path.join(IND, fn), os.path.join(PKG, 'tables', fn))
shutil.copy2(os.path.join(V8, 'data', 'independent_spatial', 'scidb11624', 'deconv_marker_genes.txt'),
             os.path.join(PKG, 'tables', 'deconv_marker_genes.txt'))
shutil.copy2(os.path.join(V8, 'data', 'independent_spatial', 'scidb11624', 'download_spatial_parallel.py'),
             os.path.join(PKG, 'scripts', 'download_spatial_parallel.py'))

for ext in ['png', 'pdf']:
    shutil.copy2(os.path.join(FIG12, 'FigV12_1_independent_spatial_validation.' + ext),
                 os.path.join(PKG, 'figures', 'FigV12_1_independent_spatial_validation.' + ext))
shutil.copy2(MAN, os.path.join(PKG, 'manuscript', 'manuscript_v12.docx'))

readme = '''# v12 reproducibility package — independent CSCC Stereo-seq spatial validation and formal submission manuscript

## What changed relative to v11
1. Added one independent CSCC Stereo-seq section from Fan et al. (Science Data Bank DOI 10.57760/sciencedb.11624), kept separate from the GSE208654 four-stage spatial data and the GSE208654-derived single-cell reference.
2. Re-ran marker-constrained NNLS deconvolution (nine compartments, same stage-balanced reference), k = 6 spatial neighbourhood analysis, 1,000 label permutations, 50 expression/detection-matched control genes per candidate and an orthogonal analysis using the authors’ published SpotMap labels.
3. Generated Figure 12 and added Results Section 3.10, Methods additions (Sections 2.1, 2.8, 2.9), a new Discussion paragraph, Limitations/Future Validation/Conclusions revisions, Table 1 and Table 5 updates, Data Availability and two references (Fan et al. 2023; Science Data Bank dataset).
4. Converted the manuscript to a formal submission manuscript (file name and build script no longer use “simulated”); English abstract = 249 words; 12 figures; 5 tables; 34 references.

## Verified structure of the independent object
- File: `spatial.rds` (150,119,371 bytes; Seurat v5 object; 55,099 genes x 7,535 spots; RNA counts layer).
- Section prefix: single section `FP200000360BL_B4` (all spot IDs share this prefix). The object does **not** contain 15 sections and does not contain HSIL or ADC sections.
- Published annotation: SpotType Malignant 4,914 / Normal 2,621; SpotMap Squamous 5,166, Fibroblast 1,134, Endothelial 485, DC 248, B 241, Macro 168, CD4.T 71, Myocyte 20, Mast 2, CD8.T/NK/Neutrophil/Glandular 0.
- Percent identities were not assumed across references; the same stage-balanced nine-compartment pseudobulk reference was used and only genes present in the object were retained.

## Key results (exact values in `tables/`)
- NNLS reference: 1,048 marker genes present; mean proportions Epithelial 0.520, Fibroblast 0.156, SMC 0.102, Macrophage 0.077, Endothelial 0.057, B/Plasma 0.043, T cell 0.027, Mast 0.017, Neutrophil 0.002.
- Deconvolution vs published SpotMap Spearman rho: Epithelial 0.599, Fibroblast 0.531, Macrophage 0.154, Endothelial 0.179, B/Plasma 0.247, T cell −0.033 (71 T-cell-labeled spots; poor T-cell QC).
- Malignant vs Normal (mean z): ITGB1 −0.002 vs 0.004 (Mann–Whitney P = 0.244); ARPC1B 0.104 vs −0.194 (P = 2.38 x 10^-14); ACTR2 0.116 vs −0.218 (P = 3.88 x 10^-22); MPscore 0.461 vs −0.864 (P < 1 x 10^-20).
- ITGB1 (detected 1,738 vs undetected 5,797; sparse rule): Fibroblast neighbourhood difference −0.007 (0.150 vs 0.158; permutation P = 0.006, q = 0.007); Macrophage +0.005 (P = 0.004); Epithelial +0.015 (P = 0.014). Matched controls: observed fibroblast −0.007 vs control mean −0.035 (95% range −0.050 to −0.015), one-sided empirical P = 0.020 for greater, two-sided P = 1.000; epithelial observed +0.015 vs control +0.082 (one-sided P = 0.039 for less, two-sided P = 0.980); macrophage two-sided P = 0.235. Author SpotMap: fibroblast −0.006 (P = 0.427), Squamous +0.030 (P = 0.008).
- ARPC1B (top 1,884 vs bottom 2,453): Fibroblast −0.037 (0.151 vs 0.188; P = 0.001, q = 0.001); Macrophage +0.034 (0.096 vs 0.062; P = 0.001, q = 0.001); Epithelial +0.014 (P = 0.025). Matched controls: macrophage observed +0.034 vs control mean +0.005 (95% range −0.003 to 0.024), 0/50 controls >= observed, empirical P = 0.020 greater and 0.020 two-sided, BH q = 0.147 across 15 candidate x compartment tests; fibroblast two-sided P = 0.608; epithelial P = 0.922. Author SpotMap: fibroblast −0.100 (P = 0.001), macrophage +0.008 (P = 0.010), Squamous +0.111 (P = 0.001).
- ACTR2: macrophage permutation P = 0.001, but matched-control empirical P = 0.118, q = 0.441.
- MPscore: Epithelial neighbourhood +0.303 (0.646 vs 0.343, P = 0.001), Fibroblast −0.141; author SpotMap Squamous +0.619, Fibroblast −0.337, Macrophage −0.030 (all P = 0.001), indicating an epithelial/malignant programme rather than a myeloid programme.

## Interpretation boundaries
- The independent section supports malignant enrichment of ARPC1B, ACTR2 and the macropinocytosis score, and nominal matched-control macrophage proximity for ARPC1B-high spots (empirical P = 0.020; BH q = 0.147, not FDR-significant).
- It does **not** replicate a fibroblast-enriched ITGB1-high niche or tumour-wide ITGB1 upregulation. ITGB1-high spots were slightly fibroblast-depleted in absolute terms and only less fibroblast-depleted than matched control genes; this is not evidence of fibroblast attraction.
- Single section (one patient prefix), no HSIL or ADC, no multi-donor inference; T-cell deconvolution QC poor; 1,048 NNLS markers and 99/106 macropinocytosis genes present; the section is independent of GSE208654 but is not a multi-donor or subtype-general validation.

## Files
- `manuscript/manuscript_v12.docx`: formal submission manuscript (Biomolecules template; 12 figures, 5 tables, 249-word English abstract, bilingual title/abstract).
- `figures/FigV12_1_independent_spatial_validation.png` and `.pdf`: Figure 12 (A spatial maps; B NNLS proportions and SpotMap QC; C independent NNLS niche; D matched-control negative controls; E orthogonal SpotMap niche).
- `scripts/18_prepare_independent_genes.py`: builds the nine-compartment reference and needed gene list.
- `scripts/19_export_independent_spatial.R`: exports selected counts, spot metadata and 50 matched control genes per candidate from the Seurat object.
- `scripts/20_independent_spatial_validation.py`: NNLS, SpotMap QC, candidate expression, k = 6 neighbourhood, permutations, matched-control empirical P and SpotMap niche.
- `scripts/21_figures_v12.R`: Figure 12.
- `scripts/22_package_v12.py`: rebuilds this package.
- `scripts/build_manuscript_v12.py`: builds the v12 manuscript from `template_converted.docx`.
- `scripts/make_v12.py`: script that generated `build_manuscript_v12.py` from v11 (audit trail).
- `tables/ind_*.csv`, `tables/ind_*.csv.gz`: all derived independent-spatial tables; `tables/reference_9comp_pseudobulk.csv.gz` and `tables/deconv_marker_genes.txt`: reference inputs.
- v11 scripts, tables and figure files remain in the package for the earlier analyses.

## Reproduction note
Public raw data are available at Science Data Bank DOI 10.57760/sciencedb.11624. The processed `spatial.rds` is 150 MB and was excluded from this zip for size; rerun `download_spatial_parallel.py` or download it from the DOI, then run scripts 18–21 in order. Python 3.8 and R 4.4.2 were used; the matched-control selection is deterministic and permutations use seed 20261224.
'''
open(os.path.join(PKG, 'README_v12.md'), 'w', encoding='utf-8', newline='\n').write(readme)

if os.path.exists(ZIP):
    os.remove(ZIP)
with zipfile.ZipFile(ZIP, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    for dp, dn, fn in os.walk(PKG):
        for f in fn:
            p = os.path.join(dp, f)
            z.write(p, os.path.relpath(p, PKG))
print('package files:', sum(len(fn) for _, _, fn in os.walk(PKG)))
print('zip:', ZIP, os.path.getsize(ZIP))