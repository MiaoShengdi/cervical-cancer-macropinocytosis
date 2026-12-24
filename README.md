# Cervical cancer macropinocytosis: analysis code

Analysis code accompanying the manuscript **"Macropinocytosis-related ITGB1 and ARPC1B in cervical cancer: subtype-specific evidence, HSIL-anchored spatial mapping and orthogonal validation"** (Biomolecules submission; Jinxin Wu, Shengdi Miao, Yong Liu and Yong Zhang, Health Science Center, Hunan Normal University).

The study is a purely in silico analysis of public bulk, single-cell, spatial transcriptomic, proteomic, 3D-genome and drug-resource data. This repository contains the analysis scripts, the 110-gene macropinocytosis input list, the standalone Table S4 gene annotation and the v20 manuscript/figure/supplement build scripts. Large public and derived data are not stored here; their accessions and original local paths are listed in `inputs/data_manifest.csv` and in the manuscript.

## Repository layout

| Path | Contents |
|---|---|
| `inputs/` | 110-gene macropinocytosis list (`MP110_gene_list.txt`), standalone Table S4 annotation (`Table_S4_MP110_gene_set.csv`) and the original data-path manifest (`data_manifest.csv`). |
| `analysis/scripts/` | Core evidence-chain scripts (01–14): GEO bulk preparation and limma, TCGA-CESC survival, HSIL/TAM single-cell evidence, virtual perturbation, downstream signature/pathway, drug-resource screens and summary figures. |
| `analysis/sensitivity_bulk/` | GSE63514 preparation, limma analysis and laser-capture-only meta-analysis sensitivity. |
| `analysis/upgrade_261/scripts/` | Main 261.OE upgrade scripts: audit, reference bulk analysis, WT consensus network and virtual KO/OE (02a–02e), upstream/TF analysis and CellChat (03 series), TCGA downstream chain (04 series), and first-generation figures/evidence/report converters (06 series). |
| `analysis/upgrade_261/03_upstream_regulation/` | Upstream summary script (`03c_summarize_upstream.py`). |
| `analysis/upgrade_261/05_drugreflector/` | DrugReflector input generation, meta-signature construction and overlap summaries. |
| `analysis/upgrade_261/optimization_v2/scripts/` | Gene-level bulk meta-analysis, extra-platform extraction, TCGA multivariable models, donor-level TAM pseudobulk, NicheNet prior activity and clean ADC drug signatures. |
| `analysis/upgrade_261/optimization_v3/scripts/` | Firth-penalised Cox models, BRD-to-compound mapping, module random-gene calibration and CellChat permutation/network-stability analyses. |
| `analysis/upgrade_261/optimization_v4/scripts/` | TCGA-CESC multi-omics attribution (CNV/methylation/miRNA/TME), pathway activity, GSE63514 validation, LIANA consensus, DepMap CRISPR, docking and short MD, and v4 evidence-table/QC scripts. |
| `analysis/upgrade_261/optimization_v5_hic/scripts/` | DLO Hi-C QC, 1 Mb compartment analysis, 100 kb candidate-locus tracks, published-overlap annotation and figures. |
| `analysis/upgrade_261/optimization_v6_tad_loop/scripts/` | 4 kb window extraction, 40 kb matrix construction, TAD insulation/boundary analysis, loop and TSS-loop analyses, depth-matched sensitivity and figures. |
| `analysis/upgrade_261/optimization_v7_orthogonal/scripts/` | Human Protein Atlas retrieval/parsing, spatial/protein orthogonal summaries and report tables. |
| `analysis/upgrade_261/optimization_v8_public_validation/scripts/` | v9–v17 validation layer: four-stage spatial deconvolution, external single-cell and survival robustness, independent CSCC Stereo-seq analysis, marker/state signatures, matched controls, depth sensitivity and figures/packaging. |
| `analysis/upgrade_261/08_manuscript/scripts/` | v20 build scripts: `build_figures_v20.py`, `build_manuscript_v20.py`, `v20_content.py`, `build_supplement_v20.py`, `v20_supp_content.py`, `build_s4_mp110_gene_table.py`, `package_v20.py` and the converted Biomolecules template. |
| `analysis/upgrade_261/08_manuscript/README_v20.md` | Description of the v20 submission package, figures, tables and back matter. |

## Data sources

| Data | Source | Use in the study |
|---|---|---|
| Bulk CSCC/ADC discovery | GEO: GSE39001, GSE9750, GSE7803, GSE6473 | Tumour–normal differential expression and gene-level meta-analysis |
| Bulk ADC external | GEO: GSE145372 | ADC meta-analysis sensitivity |
| Bulk progression | GEO: GSE63514 | Normal → CIN1–3 → cancer trend validation |
| Same-cohort spatial transcriptomics | GEO: GSE208654 (Visium v1) | Four-stage spatial mapping, NNLS deconvolution and neighbourhood analysis |
| External single-cell | GEO: GSE168652, GSE171894 | External expression and cell-type comparison |
| External survival | GEO: GSE44001 | Disease-free survival robustness |
| TCGA-CESC | TCGA | Expression, CNV, methylation, miRNA, TME scores and survival models |
| Protein | Human Protein Atlas | IHC categories and paired ProteinTalks proteomes |
| DLO Hi-C | NGDC/CNCB: CRR045288–CRR045292 | 1 Mb compartments, 40 kb TADs and depth-matched loops |
| Independent spatial section | Science Data Bank DOI 10.57760/sciencedb.11624 | Independent CSCC Stereo-seq validation |
| Drug/dependency resources | DrugReflector (Zenodo DOI 10.5281/zenodo.16921928); DepMap 24Q2 | Compound prioritisation and CRISPR dependency context |

Processed single-cell resources from the two companion studies were used as described in the manuscript Methods. Raw sequencing reads and large derived matrices should be obtained from the original repositories under their respective data-use terms.

## Requirements

- **R 4.4.2**: limma, sva/ComBat, Seurat, scTenifoldNet/scTenifoldKnk, survival, coxphf, GSVA, clusterProfiler, CellChat, NicheNet, liana and related packages.
- **Python 3.8**: numpy, pandas, scipy, statsmodels, scikit-learn, matplotlib, seaborn, openpyxl, python-docx, PyMuPDF, Pillow and requests.
- **External tools**: AutoDock Vina 1.2.5, Open Babel, OpenMM 8.2, and the DLO Hi-C processing tool referenced in the manuscript.
- Project-specific R/Python environments (`renv`, virtual environments) and package logs are not included. Package versions used in the original run are described in Methods; a fresh environment may require minor version adjustments.

## Running the code

1. Download the public datasets listed above and place them at the paths expected by the scripts. `inputs/data_manifest.csv` records the original local paths and file sizes.
2. The scripts retain the original Windows absolute paths under `E:\宫颈癌巨胞饮(Macropinocytosis)探究\...`. Set the root variable at the top of each script (for example `BASE`, `ROOT`, `base`, or `workDir`) to your clone directory.
3. Preserve the relative folder layout under `analysis/upgrade_261/`: several R scripts source sibling files with relative paths, for example `optimization_v4/scripts/01d_figure_multiomics.R` sources `scripts/00_plot_style.R`, and `optimization_v5_hic/scripts/02_qc_and_compartment.R` sources `scripts/01_hic_common.R`.
4. Run in stage order:
   1. `analysis/scripts/` (01–04 bulk/TCGA, 05–09 single-cell/perturbation, 10–14 drug/tables), plus `analysis/sensitivity_bulk/`.
   2. `analysis/upgrade_261/scripts/` and `03_upstream_regulation/` and `05_drugreflector/`.
   3. `optimization_v2` → `optimization_v3` → `optimization_v4`.
   4. `optimization_v5_hic` and `optimization_v6_tad_loop`.
   5. `optimization_v7_orthogonal` and `optimization_v8_public_validation` (v9–v17).
   6. `analysis/upgrade_261/08_manuscript/scripts/build_figures_v20.py` → `build_manuscript_v20.py` → `build_supplement_v20.py` → `build_s4_mp110_gene_table.py` → `package_v20.py`.
5. The v20 builders read the converted Biomolecules template `analysis/upgrade_261/08_manuscript/scripts/template_converted.docx` and write outputs to the directory defined by `OUT` in each script.

## Statistical and reproducibility notes

- **Bulk meta-analysis:** reference-style ComBat + limma; CSCC and ADC are analysed separately; GSE63514 uses laser-capture microdissected epithelium; GSE6473 lacks an ITGB1 probe and is treated as missing rather than imputed. Extended ADC meta-analysis with GSE145372 is reported as sensitivity, not replication.
- **Single-cell perturbation:** one WT consensus network is built per histology and reused for KO/OE targets. The 3,000-HVG sensitivity yields sparse significant genes in ADC; the ranking correlation is reported alongside the significance count.
- **Spatial analyses:** GSE208654 uses the same-cohort HSIL reference and is labelled contextual, not independent validation. The independent CSCC Stereo-seq section is normalised by total UMI per spot; candidate claims are tested against expression- and detection-matched control genes and against depth perturbation. Spot-level P values are descriptive.
- **DLO Hi-C:** matrices are not ICE/KR-balanced; loop comparisons are depth-matched and are not interpreted as gain/loss.
- **Drug and docking analyses:** DrugReflector rankings are computational priorities. AutoDock Vina docking and 50 ps OpenMM runs are hypothesis-prioritisation exercises and do not estimate binding free energy or drug efficacy.
- **Figures:** all seven main figures use a fixed 7.2-inch canvas with explicit GridSpec positions, common panel-letter placement and inset/adjacent colour bars. `build_figures_v20.py` regenerates Fig1–Fig7 (including the independent Stereo-seq figure).
- **Manuscript metadata:** the back matter follows the group's two IJMS 2026 papers, including CRediT contributions, the four grant awards, IRB/consent statements, Data and Code Availability Statements, Acknowledgments, the generative-AI statement, Conflicts of Interest and an Abbreviations table.

## Citation

Citation information will be added when the manuscript is published. Until then, please cite the manuscript title and authors listed above.

## Contact

- Shengdi Miao: miaoshengdi@hunnu.edu.cn
- Yong Zhang (corresponding author): thaddeus@hunnu.edu.cn
- Address: Health Science Center, Hunan Normal University, Changsha 410006, China

## License

MIT License. See `LICENSE`.