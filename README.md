# Cervical cancer macropinocytosis: analysis code and source tables

**Code authors:** Jinxin Wu, Shengdi Miao, Yang Liu

This repository contains analysis code and source tables accompanying the manuscript **"An evidence-grading audit of macropinocytosis-related candidates in cervical cancer"** (Biomolecules submission). The analysis is entirely in silico and uses public bulk, single-cell, spatial transcriptomic, proteomic, copy-number, methylation, miRNA and survival data. No new samples or wet-lab experiments were generated.

## Current release: v47

The complete v47 code and source tables are provided under [`v47/`](v47/) and archived in Zenodo:

- Version DOI: https://doi.org/10.5281/zenodo.25669138
- Concept DOI (latest version): https://doi.org/10.5281/zenodo.25665980

| Path | Contents |
|---|---|
| `v47/code/` | 55 analysis, plotting, manuscript-building, packaging and verification scripts (Python 3.8 / R 4.4.2) |
| `v47/source_tables/` | 84 source tables underlying the reported figure panels and supplementary tables |
| `v47/README_v47.md` | Description of the v47 evidence-grading audit and workbook index |
| `v47/CODE_MANIFEST_v47.csv` | File-level byte sizes and SHA-256 checksums |
| `v47/requirements_freeze.txt` | Python 3.8 package freeze |
| `v47/sessionInfo.txt` | R 4.4.2 session information |
| `v47/Figure2_source_values.csv` | Source values for the nine-gene TCGA-CESC multi-omics figure |
| `v47/Table_S3_MP110_gene_set.csv` | 110-gene macropinocytosis gene set |
| `v47/Table_S5_MPscore_genes.csv` | 99-gene MPscore gene set |

The v47 release is the current evidence-grading audit of all nine screen-positive genes from the 110-gene CSCC screen (GSK3B, ARPC1B, PIK3CA, ITGB1, SLC38A7, ARPC5, PARD6B, CTNNB1 and DHODH), with ACTR2 retained as a negative worked example. v47 makes eight substantive corrections: (i) the spatial transcriptomics statistic is described precisely as an unweighted standardized difference (per-gene mean difference scaled by its all-spot SD; MPscore z = 3.53, 98.87th percentile; z = 1.79, 95.53rd percentile among 13,895 genes detected in >5% of spots); (ii) the harmonic within-decile estimator is named an epithelial-stratified restricted-support descriptive estimand, with linear epithelial adjustment reserved for the WLS model; (iii) BH correction across the 110-gene screen is explicitly computed over m = 95 evaluable genes; (iv) SCC-marker correlations are reported as two BH families (81 and 9 tests); (v) the primary GSE44001 model is restricted to complete cases with tumour diameter >0 (n = 286, 38 DFS events), with n = 300 including diameter-zero cases and stage-only models retained as sensitivity analyses, and all affected HRs, CIs, P values, tables and Figure 4D are updated; (vi) epithelial content difference is reported as depth-overlap-weighted +0.721 and unweighted +0.770; (vii) the Table 2 note clarifies that spot-level WLS/OLS P values are descriptive spatial model summaries and not criterion inputs; and (viii) the Discussion states that 14 diameter-zero cases were excluded from the primary complete-case model and retained in the n = 300 sensitivity analysis. The Chinese reading version is synchronized. Earlier releases (`v46/`, `v45/`, `v44/`, `v43/`, `v41/`, and the earlier v20 materials in `analysis/` and `inputs/`) are retained unchanged for provenance only.

## Citation

Author metadata and machine-readable citation information are provided in [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json) and [`AUTHORS.md`](AUTHORS.md). The code author order is **Jinxin Wu, Shengdi Miao, Yang Liu**.

If you use this code or the source tables, please cite the corresponding manuscript and the Zenodo archive (concept DOI: https://doi.org/10.5281/zenodo.25665980).

## Reproducibility notes

- Results reported in the manuscript are regenerated from the `v47/source_tables/` files; `v47/code/verify_v47.py` checks the internal consistency of the packaged tables, figures and manuscript files.
- Public data accessions are listed in `v47/README_v47.md`. Large public and derived data are not redistributed here; they should be obtained from the original repositories under their respective data-use terms.
- The repository uses the MIT License for code (see [`LICENSE`](LICENSE)).