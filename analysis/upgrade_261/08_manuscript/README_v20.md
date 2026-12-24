# v20 high-density submission package

This package is the strict submission version with a high-density seven-figure main display and a single tables-only Supplementary Materials workbook.

## Main manuscript
- `Cervical_Cancer_Macropinocytosis_Biomolecules_v20_strict.docx`
- Biomolecules template; 7 main figures, 2 tables, 62 references (including 7 MDPI papers).
- Main text: approximately 6,690 words (excluding abstract, captions, tables and references); abstract 225 words.
- Back matter aligned with the group's two IJMS 2026 papers: expanded Supplementary Materials description, CRediT Author Contributions, four grant awards, IRB exemption and informed consent statements, Data Availability and separate Code Availability Statement, Acknowledgments, Use of Generative Artificial Intelligence statement, Conflicts of Interest and an Abbreviations table.
- Affiliation and corresponding e-mail follow the two IJMS papers: Health Science Center, Hunan Normal University, Changsha 410006, China; correspondence: thaddeus@hunnu.edu.cn.
- Code repository: https://github.com/MiaoShengdi/cervical-cancer-macropinocytosis.
- Figure 1 now includes the GSE63514 progression trend and pathway concordance (panels D–E).
- Figure 2 now includes bulk candidate–compartment marker-score correlations (panel E).
- Figure 3 now includes the 3,000-HVG perturbation sensitivity analysis (panel E).
- Figure 4 retains the compact four-panel protein/external-validation layout.
- Figure 5 retains the four-stage spatial mapping and independent-section summary.
- Figure 6 is a clean, redrawn independent Stereo-seq figure (previously in the supplement).
- Figure 7 contains the Hi-C, docking, MD and DepMap analyses.

## Supplementary Materials
- No separate Supplementary Materials Word document is used.
- All supporting information is contained in `Supplementary_Tables_v20.xlsx`; the `README` sheet lists the contents and scope of Tables S1–S4. No Supplementary Figures, Methods or Results prose are included.

## Supplementary Tables
- `Supplementary_Tables_v20.xlsx`
- README, S1_Survival, S2_Depth, S3_Perturbation, S4_MP110_Genes.
- `Table_S4_MP110_gene_set.csv` is a standalone copy of S4: all 110 macropinocytosis-related genes (107 protein-coding genes and MIR103A1, MIR103A2 and MIR107), with gene symbol, full name, functional module, effect on macropinocytosis, role in macropinocytosis and representative PMIDs.

## Figure files
- `figures_main/`: Fig1–Fig7, PNG and PDF.
- All seven figures are generated on a fixed 7.2-inch canvas with explicit axes coordinates, shared panel-letter placement, inset/adjacent colour bars and uniform margins, so columns, panel sizes and whitespace are aligned across the figure set. Run `build_figures_v20.py` to regenerate Fig1–Fig7 (including Fig6).

## Scripts
- The v20 build scripts are kept in `../../scripts/`:
  `build_manuscript_v20.py`, `v20_content.py`, `build_figures_v20.py`,
  `21_figures_v12_clean.R`, `build_s4_mp110_gene_table.py`, `mp110_gene_annotation.tsv` and `package_v20.py`.