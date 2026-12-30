# Cervical cancer macropinocytosis: analysis code and source tables

**Code authors:** Jinxin Wu, Shengdi Miao, Yang Liu

This repository contains analysis code and source tables accompanying the manuscript **"An evidence-grading audit of macropinocytosis-related candidates in cervical cancer"** (Biomolecules submission). The analysis is entirely in silico and uses public bulk, single-cell, spatial transcriptomic, proteomic, copy-number, methylation, miRNA and survival data. No new samples or wet-lab experiments were generated.

## Current release: v49

The complete v49 code and source tables are provided under [`v49/`](v49/) and archived in Zenodo:

- Version DOI: https://doi.org/10.5281/zenodo.25797387
- Concept DOI (latest version): https://doi.org/10.5281/zenodo.25665980

| Path | Contents |
|---|---|
| `v49/code/` | 58 analysis, plotting, manuscript-building, packaging and verification scripts (Python 3.8 / R 4.4.2) |
| `v49/source_tables/` | 84 source tables underlying the reported figure panels and supplementary tables |
| `v49/README_v49.md` | Description of the v49 package and workbook index |
| `v49/CODE_MANIFEST_v49.csv` | File-level byte sizes and SHA-256 checksums |
| `v49/requirements_freeze.txt` | Python 3.8 package freeze |
| `v49/sessionInfo.txt` | R 4.4.2 session information |
| `v49/Figure2_source_values.csv` | Source values for the nine-gene TCGA-CESC multi-omics figure |
| `v49/Table_S3_MP110_gene_set.csv` | 110-gene macropinocytosis gene set |
| `v49/Table_S5_MPscore_genes.csv` | 99-gene MPscore gene set |

The v49 release is a layout-only revision of v48: Figure 1 was relaid out without any numerical change. Panel A spans the full canvas so each of the four workflow boxes is about 1.43 in wide (was 0.99 in) and all text fits; panels C and D are strictly equal width (0.330 of the figure each); panel E spans 0.055–0.975 with three equal panels about 1.91 in wide (was 1.66 in), aligned at both ends; and the canvas height increases from 7.9 to 8.75 in to enlarge the vertical spacing between rows B, C/D and E. Figures 2–7, the manuscript text, captions, supplementary workbook, source tables and conclusions are unchanged from v48.

Earlier releases (`v48/`, `v47/`, `v46/`, `v45/`, `v44/`, `v43/`, `v41/`, and the earlier v20 materials in `analysis/` and `inputs/`) are retained unchanged for provenance only.

## Citation

Author metadata and machine-readable citation information are provided in [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json) and [`AUTHORS.md`](AUTHORS.md). The code author order is **Jinxin Wu, Shengdi Miao, Yang Liu**.

If you use this code or the source tables, please cite the corresponding manuscript and the Zenodo archive (concept DOI: https://doi.org/10.5281/zenodo.25665980).

## Reproducibility notes

- Results reported in the manuscript are regenerated from the `v49/source_tables/` files; `v49/code/verify_v49.py` checks the internal consistency of the packaged tables, figures and manuscript files.
- Public data accessions are listed in `v49/README_v49.md`. Large public and derived data are not redistributed here; they should be obtained from the original repositories under their respective data-use terms.
- The repository uses the MIT License for code (see [`LICENSE`](LICENSE)).
