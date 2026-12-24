# Rebuild clean ADC meta v-score WITHOUT GSE145372 (GSE145372 kept as small external check)
import os
import numpy as np
import pandas as pd
import anndata as ad

root = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究"
proc = os.path.join(root, "多组学整合_巨胞饮", "data", "processed")
base = os.path.join(root, "多组学整合_巨胞饮", "upgrade_261", "optimization_v2", "04_drugreflector_clean")
out = os.path.join(base, "inputs")
os.makedirs(out, exist_ok=True)

files = {
    "GSE39001": ("GSE39001_GPL201_symbol_expr.csv", "GSE39001_GPL201_metadata.csv"),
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

# Clean ADC meta: only GSE39001 + GSE6473, matching the bulk ComBat discovery cohorts
ds = "ADC"
cohorts = ["GSE39001", "GSE6473"]
tumor_labels = ["ADC"]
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
    fp = os.path.join(out, f"ADC_meta_v2_clean_{name}.h5ad")
    a.write_h5ad(fp)
    vv.to_csv(os.path.join(out, f"ADC_meta_v2_clean_{name}_vscore.csv"))
    print("wrote", fp, "genes", len(vv), "nonzero", int((vv != 0).sum()))

# Re-write GSE145372 standalone input from single cohort (4 ADC vs 4 Normal), unchanged logic
df, meta = cohort["GSE145372"]
g = meta.set_index("GSM")["group"]
normal = [c for c in df.columns if c in g.index and g[c] == "Normal"]
tumor = [c for c in df.columns if c in g.index and g[c] in ["ADC"]]
print("GSE145372", "Normal", len(normal), "Tumor", len(tumor), "genes", len(df))
for name, ctrl, treat in [("Tumor_vs_Normal", normal, tumor), ("Normal_vs_Tumor", tumor, normal)]:
    vv = pd.Series(vscore(df[ctrl].values.T, df[treat].values.T), index=df.index).dropna()
    a = ad.AnnData(X=vv.values.reshape(1, -1).astype(np.float32),
                   obs=pd.DataFrame(index=[name]),
                   var=pd.DataFrame({"gene_symbol": vv.index}, index=vv.index))
    fp = os.path.join(out, f"GSE145372_external_{name}.h5ad")
    a.write_h5ad(fp)
    vv.to_csv(os.path.join(out, f"GSE145372_external_{name}_vscore.csv"))
    print("wrote", fp, "genes", len(vv))