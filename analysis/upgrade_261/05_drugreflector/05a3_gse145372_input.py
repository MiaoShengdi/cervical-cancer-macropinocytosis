# 05a3_gse145372_input.py
import os
import numpy as np
import pandas as pd
import anndata as ad

root = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究"
proc = os.path.join(root, "多组学整合_巨胞饮", "data", "processed")
out = os.path.join(root, "多组学整合_巨胞饮", "upgrade_261", "05_drugreflector", "inputs")
df = pd.read_csv(os.path.join(proc, "GSE145372_symbol_expr.csv"))
df = df.rename(columns={df.columns[0]: "gene"}).groupby("gene", as_index=True).mean()
meta = pd.read_csv(os.path.join(proc, "GSE145372_metadata.csv")).set_index("GSM")["group"]
normal = [c for c in df.columns if c in meta.index and meta[c] == "Normal"]
tumor = [c for c in df.columns if c in meta.index and meta[c] == "ADC"]
print("GSE145372", df.shape, "Normal", len(normal), "Tumor", len(tumor))
mc = df[normal].values.T; mt = df[tumor].values.T
v = (mt.mean(0) - mc.mean(0)) / (np.sqrt(mt.var(0, ddof=0) + mc.var(0, ddof=0)) + ((mt.var(0, ddof=0) + mc.var(0, ddof=0)) == 0))
v = pd.Series(v, index=df.index)
for name, sign in [("Tumor_vs_Normal", 1), ("Normal_vs_Tumor", -1)]:
    vv = (v * sign).astype(float)
    a = ad.AnnData(X=vv.values.reshape(1, -1).astype(np.float32), obs=pd.DataFrame(index=[name]),
                   var=pd.DataFrame({"gene_symbol": vv.index}, index=vv.index))
    fp = os.path.join(out, f"ADC_GSE145372_{name}.h5ad")
    a.write_h5ad(fp)
    print("wrote", fp, len(vv))