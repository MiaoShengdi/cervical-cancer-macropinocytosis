# 02d_sensitivity_compare.py
import os
import pandas as pd

base = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/02_virtual_perturbation/results"
out = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/02_virtual_perturbation/tables"
os.makedirs(out, exist_ok=True)
rows = []
sets = [("SCC", "ITGB1"), ("ADC", "ARPC1B")]
for ds, target in sets:
    for mode in ["KO", "OE"]:
        f1 = os.path.join(base, f"{ds}_main5000_{target}_{mode}_full.csv")
        f2 = os.path.join(base, f"{ds}_sens3000_{target}_{mode}_full.csv")
        if not (os.path.exists(f1) and os.path.exists(f2)):
            continue
        a = pd.read_csv(f1); b = pd.read_csv(f2)
        m = a.merge(b, on="gene", suffixes=("_main", "_sens"))
        s1 = set(a.loc[(a["p.adj"] < 0.05) & (a.gene != target), "gene"])
        s2 = set(b.loc[(b["p.adj"] < 0.05) & (b.gene != target), "gene"])
        inter = s1 & s2
        jac = len(inter) / max(1, len(s1 | s2))
        rho = m["distance_main"].corr(m["distance_sens"], method="spearman")
        top50a = set(a.loc[a.gene != target].sort_values("Z", ascending=False).head(50).gene)
        top50b = set(b.loc[b.gene != target].sort_values("Z", ascending=False).head(50).gene)
        rows.append({"subtype": ds, "target": target, "mode": mode,
                     "n_sig_main": len(s1), "n_sig_sens": len(s2), "sig_overlap": len(inter),
                     "jaccard": jac, "distance_spearman": rho,
                     "top50_overlap": len(top50a & top50b),
                     "top_sig_main": ";".join(a.loc[a.gene != target].sort_values("Z", ascending=False).head(10).gene),
                     "top_sig_sens": ";".join(b.loc[b.gene != target].sort_values("Z", ascending=False).head(10).gene)})
df = pd.DataFrame(rows)
df.to_csv(os.path.join(out, "sensitivity_compare_main5000_vs_sens3000.csv"), index=False)
print(df.to_string(index=False))