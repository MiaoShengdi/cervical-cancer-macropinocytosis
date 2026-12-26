# Cervical cancer macropinocytosis: analysis code and source tables

**Code authors:** Jinxin Wu, Shengdi Miao, Yang Liu

This repository contains analysis code and source tables accompanying the manuscript **"An evidence-grading audit of macropinocytosis-related candidates in cervical cancer"** (Biomolecules submission). The analysis is entirely in silico and uses public bulk, single-cell, spatial transcriptomic, proteomic, copy-number, methylation, miRNA and survival data. No new samples or wet-lab experiments were generated.

## Current release: v45

The complete v45 code and source tables are provided under [`v45/`](v45/) and archived in Zenodo:

- Version DOI: https://doi.org/10.5281/zenodo.25668210
- Concept DOI (latest version): https://doi.org/10.5281/zenodo.25665980

| Path | Contents |
|---|---|
| `v45/code/` | 88 analysis, plotting, manuscript-building, packaging and verification scripts (Python 3.8 / R 4.4.2) |
| `v45/source_tables/` | 78 source tables underlying the reported figure panels and supplementary tables |
| `v45/README_v45.md` | Description of the v45 evidence-grading audit and workbook index |
| `v45/CODE_MANIFEST_v45.csv` | File-level byte sizes and SHA-256 checksums |
| `v45/requirements_freeze.txt` | Python 3.8 package freeze |
| `v45/sessionInfo.txt` | R 4.4.2 session information |
| `v45/Figure2_source_values.csv` | Source values for the nine-gene TCGA-CESC multi-omics figure |
| `v45/Table_S3_MP110_gene_set.csv` | 110-gene macropinocytosis gene set |
| `v45/Table_S5_MPscore_genes.csv` | 99-gene MPscore gene set |

The v45 release is the current evidence-grading audit of all nine screen-positive genes from the 110-gene CSCC screen (GSK3B, ARPC1B, PIK3CA, ITGB1, SLC38A7, ARPC5, PARD6B, CTNNB1 and DHODH), with ACTR2 retained as a negative worked example. v45 adds epithelial decile overlap diagnostics (S36), matched-control floor disclosure, corrected GSE171894 ACTR2 cell-type summaries, fully specified Methods seeds and BH families, corrected S2/S31 annotations, TCGA-CSCC adjusted OS sensitivity analyses (S51), GSE44001 diameter-zero transparency analyses (S49), and a fully synchronized Chinese reading version. Earlier releases (`v44/`, `v43/`, `v41/`, and the earlier v20 materials in `analysis/` and `inputs/`) are retained unchanged for provenance only.

## Citation

Author metadata and machine-readable citation information are provided in [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json) and [`AUTHORS.md`](AUTHORS.md). The code author order is **Jinxin Wu, Shengdi Miao, Yang Liu**.

If you use this code or the source tables, please cite the corresponding manuscript and the Zenodo archive (concept DOI: https://doi.org/10.5281/zenodo.25665980).

## Reproducibility notes

- Results reported in the manuscript are regenerated from the `v45/source_tables/` files; `v45/code/verify_v45.py` checks the internal consistency of the packaged tables, figures and manuscript files.
- Public data accessions are listed in `v45/README_v45.md`. Large public and derived data are not redistributed here; they should be obtained from the original repositories under their respective data-use terms.
- The repository uses the MIT License for code (see [`LICENSE`](LICENSE)).
