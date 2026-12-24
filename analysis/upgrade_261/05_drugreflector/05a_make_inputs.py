# 05a_make_inputs.py
# Build DrugReflector h5ad inputs from reference-style ComBat merged bulk matrices.
import os
import numpy as np
import pandas as pd
import anndata as ad

base = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
res = os.path.join(base, "01_bulk_reference", "results")
out = os.path.join(base, "05_drugreflector", "inputs")
os.makedirs(out, exist_ok=True)


def compute_vscore(control, treat):
    control = np.asarray(control, dtype=float)
    treat = np.asarray(treat, dtype=float)
    mc = np.mean(control, axis=0)
    mt = np.mean(treat, axis=0)
    vc = np.var(control, axis=0, ddof=0)
    vt = np.var(treat, axis=0, ddof=0)
    denom = np.sqrt(vc + vt) + ((vc + vt) == 0).astype(float)
    return (mt - mc) / denom


for ds in ["CSCC", "ADC"]:
    mat = pd.read_csv(os.path.join(res, f"{ds}_ComBat.csv.gz"))
    mat = mat.set_index("gene")
    meta = pd.read_csv(os.path.join(res, f"{ds}_sample_metadata.csv"))
    meta = meta.set_index("key")
    cols = [c for c in mat.columns if c in meta.index]
    mat = mat[cols]
    group = meta.loc[cols, "Type"].values
    normal = mat.loc[:, group == "Normal"].values.T
    tumor = mat.loc[:, group == "Tumor"].values.T
    print(ds, "Normal", normal.shape, "Tumor", tumor.shape)
    for name, ctrl, treat in [("Tumor_vs_Normal", normal, tumor), ("Normal_vs_Tumor", tumor, normal)]:
        v = compute_vscore(ctrl, treat)
        v = np.nan_to_num(v, nan=0.0, posinf=0.0, neginf=0.0)
        a = ad.AnnData(
            X=v.reshape(1, -1).astype(np.float32),
            obs=pd.DataFrame(index=[name]),
            var=pd.DataFrame({"gene_symbol": mat.index}, index=mat.index),
        )
        fp = os.path.join(out, f"{ds}_{name}.h5ad")
        a.write_h5ad(fp)
        s = pd.Series(v, index=mat.index)
        s.to_csv(os.path.join(out, f"{ds}_{name}_vscore.csv"))
        print("  wrote", fp, "genes", len(s), "range", round(float(v.min()), 3), round(float(v.max()), 3), "nonzero", int((v != 0).sum()))

# GSE145372 ADC sensitivity (4 tumor vs 4 normal if metadata supports)
p = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/data/processed/GSE145372_symbol_expr.csv"
if os.path.exists(p):
    df = pd.read_csv(p)
    print("GSE145372 columns", df.columns[:8].tolist(), "shape", df.shape)
    # try use metadata if present elsewhere
    mp = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/data/processed/GSE145372_metadata.csv"
    if os.path.exists(mp):
        mm = pd.read_csv(mp)
        print("GSE145372 meta", mm.columns.tolist(), mm.head(2))