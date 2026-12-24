# 05a2_make_meta_vscore.py
# Cohort-wise v-scores combined across cohorts to improve landmark coverage for DrugReflector.
import os
import numpy as np
import pandas as pd
import anndata as ad

root = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究"
proc = os.path.join(root, "多组学整合_巨胞饮", "data", "processed")
out = os.path.join(root, "多组学整合_巨胞饮", "upgrade_261", "05_drugreflector", "inputs")
os.makedirs(out, exist_ok=True)

files = {
    "GSE39001": ("GSE39001_GPL201_symbol_expr.csv", "GSE39001_GPL201_metadata.csv"),
    "GSE9750": ("GSE9750_symbol_expr.csv", "GSE9750_metadata.csv"),
    "GSE7803": ("GSE7803_symbol_expr.csv", "GSE7803_metadata.csv"),
    "GSE6473": ("GSE6473_symbol_expr.csv", "GSE6473_metadata.csv"),
    "GSE145372": ("GSE145372_symbol_expr.csv", "GSE145372_metadata.csv"),
}


def vscore(control, treat):
    mc = np.mean(control, axis=0); mt = np.mean(treat, axis=0)
    vc = np.var(control, axis=0, ddof=0); vt = np.var(treat, axis=0, ddof=0)
    den = np.sqrt(vc + vt) + ((vc + vt) == 0).astype(float)
    return (mt - mc) / den


cohort = {}
for gse, (ef, mf) in files.items():
    df = pd.read_csv(os.path.join(proc, ef))
    df = df.rename(columns={df.columns[0]: "gene"})
    df["gene"] = df["gene"].astype(str).str.strip()
    df = df.groupby("gene", as_index=True).mean()
    meta = pd.read_csv(os.path.join(proc, mf))
    meta = meta[meta["GSM"].isin(df.columns)]
    cohort[gse] = (df, meta)
    print(gse, df.shape, meta["group"].value_counts().to_dict())

for ds, cohorts, tumor_labels in [
    ("CSCC", ["GSE39001", "GSE9750", "GSE7803", "GSE6473"], ["CSCC"]),
    ("ADC", ["GSE39001", "GSE6473", "GSE145372"], ["ADC"]),
]:
    acc = {}
    for gse in cohorts:
        df, meta = cohort[gse]
        g = meta.set_index("GSM")["group"]
        normal = [c for c in df.columns if c in g.index and g[c] == "Normal"]
        tumor = [c for c in df.columns if c in g.index and g[c] in tumor_labels]
        v = pd.Series(vscore(df[normal].values.T, df[tumor].values.T), index=df.index)
        w = np.sqrt(len(normal) * len(tumor)) / (len(normal) + len(tumor))
        print(ds, gse, "Normal", len(normal), "Tumor", len(tumor), "genes", len(v), "w", round(w, 3))
        for gene, val in v.items():
            if np.isfinite(val):
                a = acc.setdefault(gene, [0.0, 0.0])
                a[0] += val * w; a[1] += w
    s = pd.Series({k: v[0] / v[1] for k, v in acc.items() if v[1] > 0}).sort_index()
    for name, direction in [("Tumor_vs_Normal", 1), ("Normal_vs_Tumor", -1)]:
        vv = (s * direction).astype(float)
        a = ad.AnnData(X=vv.values.reshape(1, -1).astype(np.float32),
                       obs=pd.DataFrame(index=[name]),
                       var=pd.DataFrame({"gene_symbol": vv.index}, index=vv.index))
        fp = os.path.join(out, f"{ds}_meta_{name}.h5ad")
        a.write_h5ad(fp)
        print("wrote", fp, "genes", len(vv), "nonzero", int((vv != 0).sum()))