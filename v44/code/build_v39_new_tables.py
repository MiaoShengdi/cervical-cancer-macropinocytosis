# -*- coding: utf-8 -*-
"""Build v39 add-on tables: 110-gene CSCC bulk screen, reproducibility map, Holm sensitivity."""
import os
import numpy as np
import pandas as pd

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
V39 = os.path.join(BASE, r"08_manuscript\v39_high_density")
OUT = os.path.join(V39, "source_tables")
V38 = os.path.join(BASE, r"08_manuscript\v38_high_density")


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]
        prev = min(prev, p[i] * n / (rank + 1))
        q[i] = prev
    return np.clip(q, 0, 1)


def holm(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    adj = np.empty(n)
    prev = 1.0
    for rank in range(n):
        i = order[rank]
        val = p[i] * (n - rank)
        prev = max(prev, val)
        adj[i] = min(1.0, prev)
    return adj


# --- S26: 110-gene CSCC bulk meta screen ---
meta = pd.read_csv(os.path.join(BASE, r"optimization_v2\01_bulk_gene_level_meta\tables\MP110_gene_level_meta_summary.csv"))
sub = meta[(meta["CSCC_primary_k"] >= 2) & (meta["CSCC_primary_P_random"].notna())].copy()
sub["q110_random"] = bh(sub["CSCC_primary_P_random"].values)
qmap = dict(zip(sub["gene"], sub["q110_random"]))
rows = []
for _, r in meta.iterrows():
    gene = r["gene"]
    k = r["CSCC_primary_k"]
    lfc = r["CSCC_primary_logFC_random"]
    p = r["CSCC_primary_P_random"]
    q = qmap.get(gene, np.nan)
    if pd.isna(k) or k < 2 or pd.isna(p):
        flag = "not_evaluable_k_lt2_or_missing"
    elif q < 0.05 and lfc > 0:
        flag = "higher_q110_lt_0.05"
    elif q < 0.05 and lfc < 0:
        flag = "lower_q110_lt_0.05"
    else:
        flag = "not_significant"
    rows.append(dict(
        gene=gene,
        focal_candidate="yes" if gene in ["ITGB1", "ARPC1B", "ACTR2"] else "no",
        CSCC_k=int(k) if pd.notna(k) else 0,
        CSCC_cohorts=r["CSCC_primary_cohorts"] if pd.notna(r["CSCC_primary_cohorts"]) else "",
        logFC_random=lfc if pd.notna(lfc) else np.nan,
        P_random=p if pd.notna(p) else np.nan,
        I2=r["CSCC_primary_I2"] if pd.notna(r["CSCC_primary_I2"]) else np.nan,
        q110_random=q if pd.notna(q) else np.nan,
        screen_flag=flag,
    ))
bulk = pd.DataFrame(rows)
# Add rank among up genes (1 = smallest P) for convenience
up = bulk[bulk["screen_flag"] == "higher_q110_lt_0.05"].sort_values("P_random")
rank = {g: i + 1 for i, g in enumerate(up["gene"])}
bulk["rank_among_up_genes"] = bulk["gene"].map(rank)
bulk = bulk[["gene", "focal_candidate", "CSCC_k", "CSCC_cohorts", "logFC_random", "P_random", "I2", "q110_random", "screen_flag", "rank_among_up_genes"]]
bulk.to_csv(os.path.join(OUT, "v39_MP110_CSCC_bulk_screen.csv"), index=False)
print("S26", bulk.shape, bulk["screen_flag"].value_counts().to_dict())
print(bulk.loc[bulk["screen_flag"].isin(["higher_q110_lt_0.05", "lower_q110_lt_0.05"]), ["gene","CSCC_k","logFC_random","P_random","q110_random","screen_flag","rank_among_up_genes"]].to_string(index=False))

# --- S27 reproducibility map ---
repro = pd.DataFrame([
    dict(layer="Bulk discovery and sensitivity meta-analysis",
         manuscript_item="Figure 1B–E; Tables S3, S7",
         data_inputs="Public GEO CSCC/ADC cohorts; public GSE63514; Table S3 gene set",
         public_reproducibility="Fully public (GEO + Table S3/S7)",
         role_in_audit="Discovery/context; hypothesis-generating only",
         supports_candidate_claim="No; post hoc exploratory"),
    dict(layer="TCGA-CESC multi-omics and survival",
         manuscript_item="Figure 2A–E; Tables S1, S3, S5",
         data_inputs="Public TCGA-CESC expression, GISTIC2 CNV, HM450 methylation, miRNA, TME scores",
         public_reproducibility="Fully public (TCGA/GDC + public annotation)",
         role_in_audit="Exploratory attribution and survival; not external validation",
         supports_candidate_claim="No; subtype-specific but unstable"),
    dict(layer="Public single-cell context",
         manuscript_item="Figure 3A–D; Figure 4C",
         data_inputs="Public GSE168652 (one tumour–normal pair) and GSE171894 (four CSCC tumours)",
         public_reproducibility="Fully public (GEO)",
         role_in_audit="Descriptive cellular context; same GSE168652 data not treated as independent layer",
         supports_candidate_claim="No; one pair/no normal controls"),
    dict(layer="Protein and external survival",
         manuscript_item="Figure 4A,B,D",
         data_inputs="Public HPA IHC/ProteinTalks and GSE44001 expression/survival",
         public_reproducibility="Fully public (HPA/GEO)",
         role_in_audit="Tissue-level protein support and single external survival check",
         supports_candidate_claim="No; tissue-level only; GSE44001 single early-stage CSCC cohort"),
    dict(layer="Four-stage same-cohort spatial mapping (GSE208654)",
         manuscript_item="Supplementary Figure S1A,B; Tables S8, S10, S14, S24",
         data_inputs="GSE208654 Visium sections; HSIL single-cell object derived from same study; two non-public in-house processed single-cell references",
         public_reproducibility="Partial: spatial matrices public, in-house single-cell references not publicly deposited",
         role_in_audit="Contextual/same-cohort mapping only; circular for validation; moved out of main figures in v39",
         supports_candidate_claim="No; no candidate or pathway conclusion depends on this layer"),
    dict(layer="Independent Stereo-seq NNLS and neighbourhood",
         manuscript_item="Figure 7A–E; Tables S15, S16, S21, S22, S23",
         data_inputs="Public CSCC Stereo-seq section (Science Data Bank DOI 10.57760/sciencedb.11624); public external reference GSE168652 + GSE171894 (660 markers)",
         public_reproducibility="Fully public (independent object + external reference)",
         role_in_audit="Single-section independent check; descriptive; no donor replication",
         supports_candidate_claim="No; effect sizes small; all 27 matched-control q > 0.05"),
    dict(layer="Independent section candidate expression, pathway and epithelial sensitivity",
         manuscript_item="Figure 5A–C; Figure 6A–D; Tables S2, S4, S6, S11–S13, S19, S20",
         data_inputs="Public CSCC Stereo-seq section; public marker modules; public gene sets",
         public_reproducibility="Fully public (Science Data Bank DOI 10.57760/sciencedb.11624)",
         role_in_audit="Single-section descriptive sensitivity; model-dependent pathway boundary",
         supports_candidate_claim="No; no pathway estimate is validated"),
    dict(layer="NNLS simulation benchmark",
         manuscript_item="Table S25; v39 benchmark script",
         data_inputs="Public external reference pseudobulk profiles; empirical marker-library sizes from public independent section",
         public_reproducibility="Fully public (simulation seed 20261225)",
         role_in_audit="Performance check of custom NNLS: per-compartment Pearson r 0.63–0.90, mean MAE 0.070, mean total-variation distance 0.316",
         supports_candidate_claim="No; supports descriptive use only, not ground-truth validation"),
    dict(layer="110-gene CSCC bulk meta screen",
         manuscript_item="Table S26; Results Section 2.1",
         data_inputs="Public GEO CSCC bulk meta-analysis summary table (110-gene panel)",
         public_reproducibility="Fully public (derived from public cohort summaries)",
         role_in_audit="Transparency context: 6 of 95 evaluable genes higher at q110 < 0.05; the three focal genes are a post hoc subset",
         supports_candidate_claim="No; four other bulk-up genes were not audited"),
    dict(layer="Multiplicity sensitivity (BH vs Holm)",
         manuscript_item="Table S28; Table 2 note; Results Section 2.6",
         data_inputs="Derived from public-table raw matched-control P values (S10, S16, S18)",
         public_reproducibility="Fully public (derived tables)",
         role_in_audit="Dependence-robust check: no comparison survives Holm across 24, 27 or 51 spatial matched-control tests",
         supports_candidate_claim="No; all adjusted P > 0.05"),
    dict(layer="Code snapshot and derived source tables",
         manuscript_item="code/ and source_tables/ in submission package",
         data_inputs="Scripts, source CSVs and workbook; raw public inputs from GEO/TCGA/HPA/Science Data Bank",
         public_reproducibility="Derived results reproducible from included source tables; upstream raw-data processing pipelines available from corresponding author",
         role_in_audit="Reproducibility audit trail; no external repository DOI is asserted in this version",
         supports_candidate_claim="No; documentation layer"),
])
repro.to_csv(os.path.join(OUT, "v39_reproducibility_map.csv"), index=False)
print("S27", repro.shape)

# --- S28 multiplicity sensitivity (BH vs Holm) ---
wbx = os.path.join(V38, "Supplementary_Tables_v38.xlsx")
s10 = pd.read_excel(wbx, sheet_name="S10_Spatial_Controls")
s16 = pd.read_excel(wbx, sheet_name="S16_Independent_Niche_Matched")
s18 = pd.read_excel(wbx, sheet_name="S18_MarkerModule_Matched")
p24 = s10["empirical_p_two_sided_equal_tailed"].dropna().astype(float).values
p27 = np.concatenate([s16["empirical_p_two_sided"].dropna().astype(float).values,
                      s18["empirical_p_two_sided"].dropna().astype(float).values])
p51 = np.concatenate([p24, p27])
rows = []
for label, p in [("four-stage_24", p24), ("independent_section_27", p27), ("combined_51", p51)]:
    q = bh(p); h = holm(p)
    rows.append(dict(family=label, n_tests=int(len(p)),
                     min_raw_p=float(np.min(p)),
                     n_raw_p_lt_005=int(np.sum(p < 0.05)),
                     min_BH_q=float(np.min(q)),
                     n_BH_q_lt_005=int(np.sum(q < 0.05)),
                     min_Holm_p=float(np.min(h)),
                     n_Holm_p_lt_005=int(np.sum(h < 0.05)),
                     note=("BH q in Table S10" if label == "four-stage_24" else
                           "BH q across 27 matched-control tests in Tables S16/S18" if label == "independent_section_27" else
                           "Combined 51-test sensitivity q in Tables S10/S16/S18")))
mult = pd.DataFrame(rows)
mult.to_csv(os.path.join(OUT, "v39_multiplicity_sensitivity.csv"), index=False)
print("S28")
print(mult.round(4).to_string(index=False))