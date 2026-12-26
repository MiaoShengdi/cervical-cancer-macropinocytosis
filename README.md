# Cervical cancer macropinocytosis: analysis code and source tables

**Code authors:** Jinxin Wu, Shengdi Miao, Yang Liu

This repository contains the v41.0.0 analysis code and source tables accompanying the manuscript **"An evidence-grading audit of macropinocytosis-related candidates in cervical cancer"** (Biomolecules submission). The analysis is entirely in silico and uses public bulk, single-cell, spatial transcriptomic, proteomic, copy-number, methylation, miRNA and survival data. No new samples or wet-lab experiments were generated.

The current release is under [`v41/`](v41/), and supersedes the earlier v20 scripts retained under [`analysis/`](analysis/) for provenance.

## Current release (v41.0.0)

| Path | Contents |
|---|---|
| `v41/code/` | 53 analysis, plotting, manuscript-building, packaging and verification scripts (Python 3.8 / R 4.4.2) |
| `v41/source_tables/` | 62 source tables underlying the reported figure panels and supplementary tables |
| `v41/README_v41.md` | Description of the v41 evidence-grading audit, revisions and workbook index |
| `v41/CODE_MANIFEST_v41.csv` | File-level byte sizes and SHA-256 checksums |
| `v41/requirements_freeze.txt` | Python 3.8 package freeze |
| `v41/sessionInfo.txt` | R 4.4.2 session information |
| `v41/Figure2_source_values.csv` | Source values for the nine-gene TCGA-CESC multi-omics figure |
| `v41/Table_S3_MP110_gene_set.csv` | 110-gene macropinocytosis gene set |
| `v41/Table_S5_MPscore_genes.csv` | 99-gene MPscore gene set |

The v41 manuscript is an evidence-grading audit of all nine screen-positive genes from the 110-gene CSCC screen (GSK3B, ARPC1B, PIK3CA, ITGB1, SLC38A7, ARPC5, PARD6B, CTNNB1 and DHODH), with ACTR2 retained as an irreconcilably heterogeneous negative example. Full methodological detail, numerical outputs and boundary conditions are given in `v41/README_v41.md` and the manuscript.

## Citation

Author metadata and machine-readable citation information are provided in [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json) and [`AUTHORS.md`](AUTHORS.md). The code author order is **Jinxin Wu, Shengdi Miao, Yang Liu**.

If you use this code or the source tables, please cite the corresponding manuscript and the archived Zenodo release (DOI to be added upon publication of the release).

## Reproducibility notes

- Results reported in the manuscript are regenerated from the `v41/source_tables/` files; `v41/code/verify_v41.py` checks the internal consistency of the packaged tables, figures and manuscript files.
- Public data accessions are listed in `v41/README_v41.md`. Large public and derived data are not redistributed here; they should be obtained from the original repositories under their respective data-use terms.
- The repository uses the MIT License (see [`LICENSE`](LICENSE)).
- The earlier v20 release materials in `analysis/` and `inputs/` are retained unchanged for provenance only. The v41 release is the version of record.