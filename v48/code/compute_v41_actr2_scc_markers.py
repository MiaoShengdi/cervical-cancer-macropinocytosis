# -*- coding: utf-8 -*-
"""Recompute ACTR2 SCC marker-score correlations on 250 primary SCC samples (replacing the duplicated-aliquot n=259 table)."""
import os, numpy as np, pandas as pd
from scipy import stats
BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
V4 = os.path.join(BASE, "optimization_v4"); INP = os.path.join(V4, "inputs"); TAB = os.path.join(V4, "01_tcga_multiomics", "tables")
V8 = os.path.join(BASE, "optimization_v8_public_validation"); ST = os.path.join(BASE, "08_manuscript", "v41_high_density", "source_tables")
genes = ["ACTR2"]
expr = pd.read_csv(os.path.join(INP, "HiSeqV2.gz"), sep="\t", index_col=0)
expr = expr[~expr.index.duplicated(keep="first")]
prim_full = [c for c in expr.columns if c.endswith("-01")]; prim_order = [c[:12] for c in prim_full]
E = expr.loc[genes, prim_full].T.copy(); E.columns = genes; E["sample12"] = prim_order
feat = pd.read_csv(os.path.join(TAB, "table_sample_level_features.csv"))
scc_ids = feat.loc[feat.histology == "SCC", "sample12"].tolist()
comps = ["B/Plasma", "Endothelial", "Fibroblast", "Macrophage", "Mast", "Neutrophil", "SMC", "T cell", "Epithelial"]
mk_all = []
for ds in ["CSCC", "ADC_treat"]:
    m = pd.read_csv(os.path.join(V8, "results", "spatial_deconv", "markers_%s.csv" % ds))
    m["compartment"] = m["cell_type"].replace({"Malignant": "Epithelial", "Normal epithelium": "Epithelial"})
    m = m[m["compartment"].isin(comps)].copy()
    m["rank"] = m.groupby("compartment")["avg_log2FC"].rank(ascending=False, method="first")
    mk_all.append(m[["compartment", "gene", "rank"]])
mk = pd.concat(mk_all).groupby(["compartment", "gene"])["rank"].mean().reset_index()
rows = []
for c in comps:
    gs = mk[mk.compartment == c].sort_values("rank").head(50)["gene"].tolist(); gs = [g for g in gs if g in expr.index]
    sub = expr.loc[gs, prim_full]
    zz = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0).fillna(0)
    score = zz.mean(axis=0).values
    dd = pd.DataFrame({"sample12": prim_order, "score": score}).merge(E, on="sample12")
    dd = dd[dd.sample12.isin(scc_ids)]
    r, p = stats.spearmanr(dd["score"], dd["ACTR2"])
    rows.append(dict(gene="ACTR2", compartment=c, rho=r, p=p, n=len(dd), histology="SCC"))
out = pd.DataFrame(rows); out["fdr"] = stats.false_discovery_control(out.p) if hasattr(stats, "false_discovery_control") else np.nan
out.to_csv(os.path.join(ST, "v41_tcga_actr2_scc_marker_correlations.csv"), index=False)
print(out.round(4).to_string(index=False))