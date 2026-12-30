# Cervical cancer macropinocytosis: analysis code and source tables

**Code authors:** Jinxin Wu, Shengdi Miao, Yang Liu

This repository contains analysis code and source tables accompanying the manuscript **"An evidence-grading audit of macropinocytosis-related candidates in cervical cancer"** (Biomolecules submission). The analysis is entirely in silico and uses public bulk, single-cell, spatial transcriptomic, proteomic, copy-number, methylation, miRNA and survival data. No new samples or wet-lab experiments were generated.

## Current release: v48

The complete v48 code and source tables are provided under [`v48/`](v48/) and archived in Zenodo:

- Version DOI: https://doi.org/10.5281/zenodo.25796902
- Concept DOI (latest version): https://doi.org/10.5281/zenodo.25665980

| Path | Contents |
|---|---|
| `v48/code/` | 57 analysis, plotting, manuscript-building, packaging and verification scripts (Python 3.8 / R 4.4.2) |
| `v48/source_tables/` | 84 source tables underlying the reported figure panels and supplementary tables |
| `v48/README_v48.md` | Description of the v48 package and workbook index |
| `v48/CODE_MANIFEST_v48.csv` | File-level byte sizes and SHA-256 checksums |
| `v48/requirements_freeze.txt` | Python 3.8 package freeze |
| `v48/sessionInfo.txt` | R 4.4.2 session information |
| `v48/Figure2_source_values.csv` | Source values for the nine-gene TCGA-CESC multi-omics figure |
| `v48/Table_S3_MP110_gene_set.csv` | 110-gene macropinocytosis gene set |
| `v48/Table_S5_MPscore_genes.csv` | 99-gene MPscore gene set |

The v48 release is a presentational revision of v47: Figures 5 and 6 were redrawn on the same 7.2-in canvas with the same typography, spine weights, panel-letter placement and blue/orange/teal/purple palette used by Figures 1–4 and 7. Figure 5A adds the annotation "76–79% at floor" beside the collapsed ITGB1 boxplot, and the Figure 5D/6C labels now use the manuscript's "linear epithelial-adjusted/adj." terminology. All data, estimates, confidence intervals, models, tables, text and conclusions are unchanged from v47.

The v47 evidence-grading audit evaluated all nine screen-positive genes from the 110-gene CSCC screen (GSK3B, ARPC1B, PIK3CA, ITGB1, SLC38A7, ARPC5, PARD6B, CTNNB1 and DHODH), with ACTR2 retained as a negative worked example. Earlier releases (`v47/`, `v46/`, `v45/`, `v44/`, `v43/`, `v41/`, and the earlier v20 materials in `analysis/` and `inputs/`) are retained unchanged for provenance only.

## Citation

Author metadata and machine-readable citation information are provided in [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json) and [`AUTHORS.md`](AUTHORS.md). The code author order is **Jinxin Wu, Shengdi Miao, Yang Liu**.

If you use this code or the source tables, please cite the corresponding manuscript and the Zenodo archive (concept DOI: https://doi.org/10.5281/zenodo.25665980).

## Reproducibility notes

- Results reported in the manuscript are regenerated from the `v48/source_tables/` files; `v48/code/verify_v48.py` checks the internal consistency of the packaged tables, figures and manuscript files.
- Public data accessions are listed in `v48/README_v48.md`. Large public and derived data are not redistributed here; they should be obtained from the original repositories under their respective data-use terms.
- The repository uses the MIT License for code (see [`LICENSE`](LICENSE)).
