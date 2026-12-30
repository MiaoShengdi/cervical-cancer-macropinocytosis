# -*- coding: utf-8 -*-
"""Create v47 source tables: complete-case GSE44001 primary model, SCC-family
documentation table, and epithelial-content comparison source values."""
import os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ST = os.path.join(ROOT, "source_tables")
V46 = os.path.join(os.path.dirname(ROOT), "v46_high_density", "source_tables")
BASE = os.path.dirname(os.path.dirname(ROOT))

# ---- GSE44001 adjustment sensitivity (relabel primary = complete case n=286)
sens = pd.read_csv(os.path.join(V46, "v44_gse44001_adjustment_sensitivity.csv"))
swap = {
    "diameter_gt0_adjusted": "primary_complete_case",
    "primary_adjusted": "sensitivity_diameter0_included",
    "stage_only": "stage_only_sensitivity",
}
sens["model"] = sens["model"].replace(swap)
subset_map = {
    "diameter_gt0": "diameter_gt0_complete_case",
    "all_diameter_including_zero": "all_diameter_including_zero",
}
sens["subset"] = sens["subset"].replace(subset_map)
order = {"primary_complete_case": 0, "sensitivity_diameter0_included": 1,
         "stage_only_sensitivity": 2}
sens["_o"] = sens["model"].map(order)
sens = sens.sort_values(["_o", "gene"]).drop(columns="_o")
sens.to_csv(os.path.join(ST, "v47_gse44001_adjustment_sensitivity.csv"), index=False)

# ---- GSE44001 DFS for nine genes plus ACTR2: univariable n=300; primary adjusted n=286
old = pd.read_csv(os.path.join(V46, "v41_gse44001_dfs_9genes.csv"))
prim = sens[sens["model"] == "primary_complete_case"].set_index("gene")
out = old[["cohort", "gene", "HR_uni", "CI_low_uni", "CI_high_uni", "P_uni"]].copy()
out["n_univariable"] = 300
out["events_univariable"] = 38
out["n_adj"] = 286
out["events_adj"] = 38
out["HR_adj"] = out["gene"].map(prim["HR"])
out["CI_low_adj"] = out["gene"].map(prim["CI_low"])
out["CI_high_adj"] = out["gene"].map(prim["CI_high"])
out["P_adj"] = out["gene"].map(prim["P"])
out = out[["cohort", "gene", "n_univariable", "events_univariable",
           "HR_uni", "CI_low_uni", "CI_high_uni", "P_uni",
           "n_adj", "events_adj", "HR_adj", "CI_low_adj", "CI_high_adj", "P_adj"]]
out.to_csv(os.path.join(ST, "v47_gse44001_dfs_9genes.csv"), index=False)

# ---- nine-gene audit table with updated primary GSE44001 values and verdict text
aud = pd.read_csv(os.path.join(V46, "v42_nine_gene_audit.csv"))
adj = prim
aud["gse44001_DFS_HR_adj"] = aud["gene"].map(adj["HR"])
aud["gse44001_DFS_P_adj"] = aud["gene"].map(adj["P"])
aud["gse44001_adj_model"] = "complete-case diameter>0 n=286"
repl = {
    "GSK3B": [("P = 0.73", "P = 0.72")],
    "ARPC1B": [("P = 0.156", "P = 0.167")],
    "ITGB1": [("P = 0.934", "P = 0.906")],
    "PARD6B": [("HR 1.552, P = 0.00098", "HR 1.550, P = 0.00097")],
    "CTNNB1": [("P = 0.160", "P = 0.165")],
}
for i, r in aud.iterrows():
    v = r["verdict"]
    for a, b in repl.get(r["gene"], []):
        v = v.replace(a, b)
    aud.at[i, "verdict"] = v
aud.to_csv(os.path.join(ST, "v47_nine_gene_audit.csv"), index=False)

# ---- epithelial content comparison (for +0.721 weighted vs +0.770 unweighted)
w = pd.read_csv(os.path.join(V46, "v46_spot_weights.csv"))
ind = os.path.join(BASE, "optimization_v8_public_validation", "results",
                   "spatial_independent_validation")
spots = pd.read_csv(os.path.join(ind, "ind_spatial_spot_level_with_LOO.csv.gz"),
                    usecols=["spot_id", "SpotType"])
mod = pd.read_csv(os.path.join(ind, "ind_marker_module_scores.csv.gz"))
d = w.merge(spots, on="spot_id", how="inner").merge(mod, on="spot_id", how="inner")
d["malignant"] = (d["SpotType"] == "Malignant").astype(int)
m = d[d["malignant"] == 1]
n = d[d["malignant"] == 0]
rows = [
    dict(statistic="unweighted mean difference", malignant_mean=m["Epithelial"].mean(),
         normal_mean=n["Epithelial"].mean(),
         difference=m["Epithelial"].mean() - n["Epithelial"].mean(), weighting="none"),
    dict(statistic="depth-overlap-weighted mean difference",
         malignant_mean=np.sum(m["w"] * m["Epithelial"]) / np.sum(m["w"]),
         normal_mean=np.sum(n["w"] * n["Epithelial"]) / np.sum(n["w"]),
         difference=np.sum(m["w"] * m["Epithelial"]) / np.sum(m["w"])
         - np.sum(n["w"] * n["Epithelial"]) / np.sum(n["w"]),
         weighting="spot-level depth overlap weights"),
]
pd.DataFrame(rows).to_csv(os.path.join(ST, "v47_epithelial_content_difference.csv"), index=False)
print("v47 GSE44001 primary PARD6B:", prim.loc["PARD6B", ["HR", "CI_low", "CI_high", "P"]].to_dict())
print("epithelial differences:", [round(x["difference"], 6) for x in rows])