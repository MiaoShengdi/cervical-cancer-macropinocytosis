# Cervical cancer macropinocytosis: analysis code and source tables

**Code authors:** Jinxin Wu, Shengdi Miao, Yang Liu

This repository contains analysis code and source tables accompanying the manuscript **"An evidence-grading audit of macropinocytosis-related candidates in cervical cancer"** (Biomolecules submission). The analysis is entirely in silico and uses public bulk, single-cell, spatial transcriptomic, proteomic, copy-number, methylation, miRNA and survival data. No new samples or wet-lab experiments were generated.

## Current release: v46

The complete v46 code and source tables are provided under [`v46/`](v46/) and archived in Zenodo:

- Version DOI: https://doi.org/10.5281/zenodo.25668747
- Concept DOI (latest version): https://doi.org/10.5281/zenodo.25665980

| Path | Contents |
|---|---|
| `v46/code/` | 54 analysis, plotting, manuscript-building, packaging and verification scripts (Python 3.8 / R 4.4.2) |
| `v46/source_tables/` | 80 source tables underlying the reported figure panels and supplementary tables |
| `v46/README_v46.md` | Description of the v46 evidence-grading audit and workbook index |
| `v46/CODE_MANIFEST_v46.csv` | File-level byte sizes and SHA-256 checksums |
| `v46/requirements_freeze.txt` | Python 3.8 package freeze |
| `v46/sessionInfo.txt` | R 4.4.2 session information |
| `v46/Figure2_source_values.csv` | Source values for the nine-gene TCGA-CESC multi-omics figure |
| `v46/Table_S3_MP110_gene_set.csv` | 110-gene macropinocytosis gene set |
| `v46/Table_S5_MPscore_genes.csv` | 99-gene MPscore gene set |

The v46 release is the current evidence-grading audit of all nine screen-positive genes from the 110-gene CSCC screen (GSK3B, ARPC1B, PIK3CA, ITGB1, SLC38A7, ARPC5, PARD6B, CTNNB1 and DHODH), with ACTR2 retained as a negative worked example. v46 replaces the panel-restricted random-set comparison with a transcriptome-wide random 99-gene null (13,805 non-macropinocytosis genes detected in >5% of spots; expression-decile-matched null z = 0.42, upper-tail empirical P = 0.365), discloses the L2-regularized logistic overlap weights (C = 1.0), separates TCGA sample sizes by assay in Table 1 (303 expression/TME, 290 copy-number, 302 promoter methylation, 301 miRNA), corrects the Figure 2D censoring arithmetic (227 with follow-up, 10 zero-time censored, 217 informative; ADC 43, 2, 41), aligns SLC38A7 survival wording with its P values, clarifies restricted versus all-spot OLS/WLS estimates, corrects the Table 2 note to Table S43, and synchronizes the Chinese reading version. Earlier releases (`v45/`, `v44/`, `v43/`, `v41/`, and the earlier v20 materials in `analysis/` and `inputs/`) are retained unchanged for provenance only.

## Citation

Author metadata and machine-readable citation information are provided in [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json) and [`AUTHORS.md`](AUTHORS.md). The code author order is **Jinxin Wu, Shengdi Miao, Yang Liu**.

If you use this code or the source tables, please cite the corresponding manuscript and the Zenodo archive (concept DOI: https://doi.org/10.5281/zenodo.25665980).

## Reproducibility notes

- Results reported in the manuscript are regenerated from the `v46/source_tables/` files; `v46/code/verify_v46.py` checks the internal consistency of the packaged tables, figures and manuscript files.
- Public data accessions are listed in `v46/README_v46.md`. Large public and derived data are not redistributed here; they should be obtained from the original repositories under their respective data-use terms.
- The repository uses the MIT License for code (see [`LICENSE`](LICENSE)).