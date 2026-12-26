# Cervical cancer macropinocytosis: analysis code and source tables

**Code authors:** Jinxin Wu, Shengdi Miao, Yang Liu

This repository contains analysis code and source tables accompanying the manuscript **"An evidence-grading audit of macropinocytosis-related candidates in cervical cancer"** (Biomolecules submission). The analysis is entirely in silico and uses public bulk, single-cell, spatial transcriptomic, proteomic, copy-number, methylation, miRNA and survival data. No new samples or wet-lab experiments were generated.

## Current release: v43

The complete v43 code and source tables are provided under [`v43/`](v43/) and archived in Zenodo:

- Version DOI: https://doi.org/10.5281/zenodo.25667180
- Concept DOI (latest version): https://doi.org/10.5281/zenodo.25665980

| Path | Contents |
|---|---|
| `v43/code/` | 73 analysis, plotting, manuscript-building, packaging and verification scripts (Python 3.8 / R 4.4.2) |
| `v43/source_tables/` | 71 source tables underlying the reported figure panels and supplementary tables |
| `v43/README_v43.md` | Description of the v43 evidence-grading audit and workbook index |
| `v43/CODE_MANIFEST_v43.csv` | File-level byte sizes and SHA-256 checksums |
| `v43/requirements_freeze.txt` | Python 3.8 package freeze |
| `v43/sessionInfo.txt` | R 4.4.2 session information |
| `v43/Figure2_source_values.csv` | Source values for the nine-gene TCGA-CESC multi-omics figure |
| `v43/Table_S3_MP110_gene_set.csv` | 110-gene macropinocytosis gene set |
| `v43/Table_S5_MPscore_genes.csv` | 99-gene MPscore gene set |

The v43 manuscript is an evidence-grading audit of all nine screen-positive genes from the 110-gene CSCC screen (GSK3B, ARPC1B, PIK3CA, ITGB1, SLC38A7, ARPC5, PARD6B, CTNNB1 and DHODH), with ACTR2 retained as an irreconcilably heterogeneous negative example. The v41 release under `v41/` and the earlier v20 materials in `analysis/` and `inputs/` are retained unchanged for provenance only.

## Citation

Author metadata and machine-readable citation information are provided in [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json) and [`AUTHORS.md`](AUTHORS.md). The code author order is **Jinxin Wu, Shengdi Miao, Yang Liu**.

If you use this code or the source tables, please cite the corresponding manuscript and the Zenodo archive (concept DOI: https://doi.org/10.5281/zenodo.25665980).

## Reproducibility notes

- Results reported in the manuscript are regenerated from the `v43/source_tables/` files; `v43/code/verify_v43.py` checks the internal consistency of the packaged tables, figures and manuscript files.
- Public data accessions are listed in `v43/README_v43.md`. Large public and derived data are not redistributed here; they should be obtained from the original repositories under their respective data-use terms.
- The repository uses the MIT License for code (see [`LICENSE`](LICENSE)).
