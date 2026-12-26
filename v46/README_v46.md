# Cervical cancer macropinocytosis evidence-grading audit — reproducibility package (v46)

This package accompanies the manuscript **“An evidence-grading audit of macropinocytosis-related candidates in cervical cancer”** (Biomolecules submission). It contains the manuscript files, supplementary workbook, main and supplementary figures, source tables, and analysis/build scripts for all reported numbers.

## Study in one paragraph

The audit evaluates nine genes that met the within-family BH threshold in a curated 110-gene bulk CSCC discovery screen (GSK3B, ARPC1B, PIK3CA, ITGB1, SLC38A7, ARPC5, PARD6B, CTNNB1 and DHODH), plus ACTR2 as a negative worked example. Four explicit criteria were applied uniformly: (i) bulk CSCC direction concordance with platform sensitivity and leave-one-out robustness; (ii) ADC discovery and extended-set replication; (iii) independent GSE44001 adjusted DFS association (P < 0.05); (iv) functional or pharmacological actionability. Single-section spatial estimates are descriptive and are not criterion inputs. No gene met (i)–(iii) together (0/9), and criterion (iv) is not testable with the public data used here. The result is a negative validation audit, not a claim that any gene has no biological effect.

## Criterion-level result

| Criterion | Pass | Not testable | Fail |
|---|---|---|---|
| (i) Bulk CSCC concordant platform/LOO | GSK3B, PIK3CA, ARPC5, CTNNB1 | — | ITGB1, ARPC1B, SLC38A7, PARD6B, DHODH |
| (ii) ADC discovery + extended, same direction, P < 0.05 | GSK3B, ARPC5 (nominal) | PARD6B (no discovery probe) | ARPC1B, PIK3CA, ITGB1, SLC38A7, CTNNB1, DHODH |
| (iii) Independent GSE44001 adjusted DFS P < 0.05 | PARD6B | — | ITGB1, ARPC1B, PIK3CA, SLC38A7, ARPC5, CTNNB1, GSK3B, DHODH |
| (iv) Functional or pharmacological actionability | — | All nine genes | — |
| Overall | 0/9 met (i)–(iii) together | — | No validated candidate |

ACTR2 fails all testable criteria (i)–(iii) and is retained only as a negative worked example. GSK3B and ARPC5 passed (i) plus nominal (ii); PARD6B passed (iii) only; PIK3CA and CTNNB1 passed (i) only; ITGB1, ARPC1B, SLC38A7 and DHODH failed criteria (i)–(iii).

## Package contents

- `Cervical_Cancer_Macropinocytosis_Biomolecules_v46_strict.docx` — English submission manuscript (196-word abstract, 3 tables, 7 main figures).
- `Cervical_Cancer_Macropinocytosis_Biomolecules_v46_中文阅读版.docx` — Chinese reading version for the authors (not a submission file).
- `Supplementary_Tables_v46.xlsx` — 47-sheet workbook (README first, then the 46 data sheets listed in the README sheet, including S49, S50 and S51).
- `figures_main/` — Fig1–Fig7 PNG/PDF files embedded byte-for-byte in the manuscript.
- `figures_supp/` — Supplementary figure files in PNG and PDF.
- `source_tables/` — CSV source tables for all manuscript and supplementary numbers, including `v43_epithelial_window_sensitivity.csv`, the restricted per-feature means in `v41_epithelial_restricted_overlap.csv`, `v44_gse44001_adjustment_sensitivity.csv`, `v44_tcga_zero_time_audit.csv`, `v44_tcga_zero_time_sensitivity.csv`, `v44_tcga_10genes_top_negative_mirna.csv`, `v44_tcga_10genes_mirna_pairwise_full.csv`, the `v44_tcga_actr2_*` tables, `v45_tcga_cscc_adjusted_os.csv`, and the v46 transcriptome-wide random-set tables `v46_mp_distribution_stats.csv`, `v46_transcriptome_random99_summary.csv` and `v46_spot_weights.csv`.
- `code/` — analysis, figure, build and verification scripts, including `compute_v45_tcga_adjusted_os.R`, `compute_v46_overlap_weights.py`, `compute_v46_transcriptome_random_null.R`, `build_manuscript_v46.py`, `build_chinese_v46.py`, `build_v46_supp.py`, `build_review_report_v46.py`, `package_v46.py` and `verify_v46.py`.
- `requirements_freeze.txt`, `sessionInfo.txt` — software environment.
- `v46_high_density_package.zip` — complete archive of this directory (manuscript, workbook, figures, source tables, code and review report).
- `CODE_MANIFEST_v46.csv` — relative path, size and SHA-256 for every packaged file.
- `Review_Report_v45_to_v46.docx` — adversarial review and item-by-item response for this revision cycle (internal record; not for journal submission).

## Supplementary workbook map (selected)

- S1 — current survival models for the nine screen-positive genes plus ACTR2 (TCGA-CSCC/ADC univariable OS, n = 217/41 informative after excluding zero-time censored records; TCGA-CSCC complete-case models adjusted for age + stage, n = 205, and age + stage + grade, n = 184; GSE44001 univariable and diameter+stage-adjusted DFS, n = 300; TCGA-CSCC ITGB1 TME sensitivity, n = 217).
- S6 — all-spot versus restricted epithelial deciles 2–8 estimands, epithelial decile overlap diagnostics and focal-candidate restricted estimates (harmonic, restricted per-feature unweighted decile mean, restricted depth-overlap WLS, decile-FE OLS).
- S16 — all 27 matched-control tests (15 NNLS + 12 marker-module); five raw two-sided P = 0.039216 = 2/51, the empirical matched-control floor 2/(50+1), and minimum BH q = 0.212.
- S26 — 110-gene bulk CSCC discovery screen (95 evaluable; six higher, three lower).
- S31 — nine-gene audit (10 rows: nine screen-positive genes plus ACTR2), with criterion (i)–(iv) decisions, ADC, platform/LOO, TCGA multi-omics/OS (pairwise-complete miRNA, n ≥ 100 per gene, BH within 908 eligible miRNAs per gene; top negative miRNA name and pairwise n), GSE44001 DFS, descriptive full-section and restricted spatial estimates and overall verdict.
- S32 — nine-gene independent-section depth-weighted, unweighted and full-slice epithelial-WLS estimates.
- S34 — transcriptome-wide random 99-gene null: unweighted MPscore percentiles across 55,099 genes and 13,895 expressed genes, and observed depth-weighted difference (+0.270) versus 500 unmatched and 500 mean-expression-decile-matched random 99-gene sets from 13,805 non-macropinocytosis genes detected in >5% of spots (matched null mean +0.194, SD 0.183, z = 0.42, upper-tail empirical P = 0.365; unmatched null mean +0.022, SD 0.172, z = 1.44, P = 0.078).
- S38 — HM450 probe annotation (163 annotated probes; 115 promoter probes).
- S42 — nine-gene bulk CSCC platform sensitivity and leave-one-out meta-analysis (PARD6B primary k = 2, sensitivity k = 3; ITGB1, SLC38A7 and DHODH primary k = 3, sensitivity k = 4).
- S43 — nine-gene ADC discovery and extended meta-analysis with gene-specific k.
- S44–S46 — nine-gene descriptive single-cell summary, GSE168652 cell-type means and GSE171894 donor-level cell-type means.
- S47 — nine-gene restricted epithelial deciles 2–8 harmonic bootstrap and decile-fixed-effect OLS estimates (descriptive; not a criterion input).
- S48 — restricted epithelial-window sensitivity (deciles 2–5, 2–6, 2–7, 2–8 and 3–8) for nine genes, ACTR2 and MPscore: harmonic estimate and 95% bootstrap CI, unweighted decile mean, and depth-adjusted decile-FE OLS with HC3 P values.
- S49 — GSE44001 adjustment-model sensitivity for nine genes plus ACTR2: primary diameter + stage (n = 300; 14 diameter-0 patients all censored without a DFS event), stage only, and diameter > 0 subset (n = 286, 38 events).
- S50 — TCGA zero-time censoring audit (227/43 with follow-up, 10/2 zero-time censored, 217/41 informative, 54/10 events) and per-gene HR/P sensitivity when zero-time records were retained.
- S51 — TCGA-CSCC overall-survival sensitivity for nine genes plus ACTR2: complete-case Cox models adjusted for age + stage (n = 205; 53 events) and age + stage + grade (n = 184; 43 events).

## Reproducibility notes

- Environment: R 4.4.2 and Python 3.8; Python package pins are in `requirements_freeze.txt`; R session details are in `sessionInfo.txt`.
- Random seeds: bootstrap, random-gene-set and NNLS-simulation analyses used seed 20261225; independent-section niche permutation and matched-control analyses used seed 20261224.
- Bulk analysis: limma and DerSimonian–Laird random-effects meta-analysis. Platform sensitivity substitutes GPL6244 for GPL201 where a GPL201 probe exists (29 tumour/12 normal replaced by 18/5; matrix 82/43 = 82 tumour/43 normal) and adds GPL6244 where no GPL201 probe exists: as a fourth cohort for ITGB1, SLC38A7 and DHODH and as a third cohort for PARD6B.
- Spatial analysis: independent CSCC Stereo-seq section (Science Data Bank DOI 10.57760/sciencedb.11624), total-UMI normalisation, four weighting schemes, restricted epithelial deciles 2–8. Overlap weights were estimated from an L2-regularized logistic model (C = 1.0) of malignancy on standardized log nCount, log nFeature, their squares and their interaction; the resulting 7,535 spot weights are in `source_tables/v46_spot_weights.csv`. Extreme deciles have sparse malignant–normal overlap, so all-spot epithelial-adjusted estimates are extrapolation-dependent; the primary epithelial-adjusted descriptive estimand is the harmonic-weighted restricted contrast, with restricted depth-overlap WLS and decile-fixed-effect OLS reported alongside it. Within restricted deciles 2–8, the decile-FE OLS estimate was +0.339 and restricted depth-overlap WLS +0.239 (95% CI 0.147–0.329); across all spots, the decile-FE OLS estimate was +0.262 (95% CI 0.190–0.333) and the depth-overlap WLS model with linear epithelial adjustment was −0.188 (SE 0.031). A deciles 2–7 window (excluding decile 8, which has only 26 normal spots) gives PARD6B +0.105 (95% CI 0.024–0.188) and MPscore +0.177 (0.100–0.256).
- Random-gene-set null: the depth-weighted MPscore (+0.270) was compared with 500 random 99-gene sets drawn without replacement from 13,805 non-macropinocytosis genes detected in >5% of spots, unmatched and matched on mean-expression decile (unique genes within each matched set; 10 deciles from the pooled gene mean-expression distribution; seed 20261225). Matched null mean +0.194 (SD 0.183), z = 0.42, upper-tail empirical P = 0.365; unmatched null mean +0.022 (SD 0.172), z = 1.44, P = 0.078. The depth-weighted score was not superior to expression-matched random 99-gene sets. The unweighted MPscore percentile (98.9th of 55,099 genes; 95.5th of 13,895 expressed genes) is a descriptive rank statistic only.
- Annotation: the nine-gene HM450 annotation contains 163 annotated probes, of which 115 are promoter probes (GSK3B 12, ARPC1B 14, PIK3CA 17, ITGB1 18, SLC38A7 11, ARPC5 11, PARD6B 10, CTNNB1 15 and DHODH 7). ACTR2 was recomputed separately with 10 promoter probes.
- Survival sets: TCGA-CSCC 217 informative of 227 with follow-up (10 zero-time censored; 54 OS events) and TCGA-ADC 41 of 43 (2 zero-time censored; 10 OS events); retaining zero-time records leaves all HR and P values unchanged (maximum absolute difference ≤ 8.1×10⁻¹⁶). ITGB1 TME sensitivity HR 1.488–1.687, combined 1.623, all P ≤ 0.0061. Complete-case TCGA-CSCC adjusted models: ITGB1 HR 1.761 (age + stage; P = 0.00012) and 1.613 (age + stage + grade; P = 0.0028); treatment was not adjusted because radiotherapy records were missing or ambiguously coded.
- miRNA correlations: pairwise-complete Spearman per miRNA (n ≥ 100; 908 eligible miRNAs per gene), BH within each gene. ITGB1 hsa-miR-378a-5p FDR 2.1×10⁻¹¹ (n = 301); ARPC1B hsa-miR-23b-3p FDR 6.9×10⁻⁷ (n = 301); ACTR2 hsa-miR-20b-3p n = 287, FDR 2.9×10⁻⁴.
- GSE44001 adjustment sensitivity: PARD6B primary HR 1.552 (P = 0.00098), stage-only 1.567 (P = 0.00063), diameter > 0 1.550 (P = 0.00097); ARPC1B nominal only when diameter was omitted (P = 0.047) and not in primary (P = 0.156) or diameter > 0 (P = 0.167). The 14 patients with recorded diameter 0 were all censored without a DFS event and are retained only in the primary model as a sensitivity issue.
- Code and source tables are archived in Zenodo at https://doi.org/10.5281/zenodo.25665980 and maintained at https://github.com/MiaoShengdi/cervical-cancer-macropinocytosis — repository authors **Jinxin Wu, Shengdi Miao, Yang Liu**.

## Scope limits

This is a public-data, in silico audit. The independent spatial section is a single CSCC section without donor-level replication; GSE168652 contains one tumour–normal pair and GSE171894 contains four tumours without normal controls; the ADC discovery cohorts are small (18 tumour/16 normal); no wet-lab, functional uptake or pharmacological assay was performed. Failure to meet a criterion denotes insufficient public support at the defined threshold, not evidence of no biological effect. Criterion (iv) is not testable from these data.