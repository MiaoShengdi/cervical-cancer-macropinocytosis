# 03d_summarize_cellchat.py
import os
import pandas as pd
import numpy as np
root = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
ccdir = os.path.join(root, "03_upstream_regulation/cellchat")
outdir = os.path.join(root, "03_upstream_regulation/tables")
os.makedirs(outdir, exist_ok=True)
rows = []
lit = []
for ds in ["SCC", "ADC"]:
    for grp in ["Treat", "Control"]:
        f = os.path.join(ccdir, f"cellchat_{ds}_{grp}_to_macrophage_LR.csv")
        if not os.path.exists(f):
            continue
        d = pd.read_csv(f)
        it = d[d["receptor"].fillna("").str.contains("ITGB1")].copy()
        rows.append({"dataset": ds, "group": grp, "n_macrophage_LR": len(d), "n_ITGB1_receptor_LR": len(it),
                     "sum_prob_all": d["prob"].sum(), "sum_prob_ITGB1": it["prob"].sum(),
                     "top_ITGB1": "; ".join(it.sort_values("prob", ascending=False).head(5)["interaction_name"].tolist()),
                     "top_all": "; ".join(d.sort_values("prob", ascending=False).head(5)["interaction_name"].tolist())})
        d["dataset"] = ds; d["group"] = grp; d["is_ITGB1"] = d["receptor"].fillna("").str.contains("ITGB1")
        lit.append(d)
    # comparison Treat vs Control by interaction/source
    t = [x for x in lit if x["dataset"].iloc[0] == ds and x["group"].iloc[0] == "Treat"]
    c = [x for x in lit if x["dataset"].iloc[0] == ds and x["group"].iloc[0] == "Control"]
    if t and c:
        t = t[0]; c = c[0]
        keys = ["source", "ligand", "receptor", "interaction_name", "pathway_name"]
        m = t.groupby(keys, dropna=False)["prob"].max().rename("prob_Treat").to_frame().join(
            c.groupby(keys, dropna=False)["prob"].max().rename("prob_Control"), how="outer").reset_index()
        m["delta_Treat_minus_Control"] = m["prob_Treat"].fillna(0) - m["prob_Control"].fillna(0)
        m["is_ITGB1_receptor"] = m["receptor"].fillna("").str.contains("ITGB1")
        m["dataset"] = ds
        m.sort_values("prob_Treat", ascending=False).to_csv(os.path.join(outdir, f"cellchat_{ds}_macrophage_LR_Treat_vs_Control.csv"), index=False)
pd.DataFrame(rows).to_csv(os.path.join(outdir, "cellchat_group_summary.csv"), index=False)
all_lr = pd.concat(lit, ignore_index=True)
all_lr.sort_values(["dataset", "group", "prob"], ascending=[True, True, False]).to_csv(os.path.join(outdir, "cellchat_all_to_macrophage_LR_long.csv"), index=False)
print(pd.DataFrame(rows).to_string(index=False))