# -*- coding: utf-8 -*-
"""TCGA-CESC layer for all nine screen-positive genes on 303 primary tumours (-01 only)."""
import os, gzip, json
import numpy as np
import pandas as pd
from scipy import stats

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
V4 = os.path.join(BASE, "optimization_v4")
INP = os.path.join(V4, "inputs")
TAB = os.path.join(V4, "01_tcga_multiomics", "tables")
V8 = os.path.join(BASE, "optimization_v8_public_validation")
ST = os.path.join(BASE, "08_manuscript", "v41_high_density", "source_tables")
GENES = ["GSK3B", "ARPC1B", "PIK3CA", "ITGB1", "SLC38A7", "ARPC5", "PARD6B", "CTNNB1", "DHODH"]
FOCAL = {"ITGB1", "ARPC1B", "ACTR2"}

def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, idx in enumerate(order[::-1], start=1):
        val = min(prev, p[idx] * n / (n - rank + 1))
        q[idx] = val
        prev = val
    return q

def spearman(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 4:
        return np.nan, np.nan, int(ok.sum())
    r, p = stats.spearmanr(x[ok], y[ok])
    return float(r), float(p), int(ok.sum())

# ---------------- expression, primary tumours only ----------------
expr = pd.read_csv(os.path.join(INP, "HiSeqV2.gz"), sep="\t", index_col=0)
expr = expr[~expr.index.duplicated(keep="first")]
prim_cols = [c for c in expr.columns if c.endswith("-01")]
assert len(prim_cols) == 303, len(prim_cols)
E = expr.loc[GENES, prim_cols].T.copy()
E["sample12"] = [c[:12] for c in E.index]
assert E.sample12.nunique() == 303
print("expression primary tumours:", E.shape)

# ---------------- sample-level features (v4 table = 303 primary tumours) ----------------
feat = pd.read_csv(os.path.join(TAB, "table_sample_level_features.csv"))
assert len(feat) == 303 and feat.sample12.nunique() == 303
print("v4 histology:", feat.histology.value_counts().to_dict())
# check sample12 sets overlap
print("overlap v4 and expression:", len(set(feat.sample12) & set(E.sample12)))
meta = feat[["sample12", "histology", "TME_Macrophage", "TME_CAF", "TME_Endothelial", "TME_Tcell", "TME_Cytotoxic"]].copy()

# ---------------- CNV ----------------
cnv_raw = pd.read_csv(os.path.join(INP, "Gistic2_CopyNumber_Gistic2_all_data_by_genes.gz"), sep="\t", index_col=0)
cnv_raw = cnv_raw[~cnv_raw.index.duplicated(keep="first")]
cnv_cols = [c for c in cnv_raw.columns if c[:12] in set(E.sample12)]
print("CNV columns mapped:", len(cnv_cols))
C = cnv_raw.reindex(GENES)[cnv_cols].T.copy()
C["sample12"] = [c[:12] for c in C.index]
C = C.drop_duplicates("sample12")

# ---------------- promoter methylation ----------------
meth_path = os.path.join(ST, "v41_tcga_methylation_promoter_9genes.csv.gz")
if not os.path.exists(meth_path):
    raise FileNotFoundError(meth_path + " -- run extract_v41_methylation_9genes.py first")
M = pd.read_csv(meth_path).set_index("sample12")
M = M[[g for g in GENES if g in M.columns]]

# ---------------- TME ----------------
T = pd.read_csv(os.path.join(TAB, "table_TME_scores.csv"))
T = T.rename(columns={"sample": "sample12"}) if "sample" in T.columns else T
if "sample12" not in T.columns:
    T = T.rename(columns={T.columns[0]: "sample12"})

# ---------------- marker scores (9 compartments) ----------------
DEC = os.path.join(V8, "results", "spatial_deconv")
comps = ["B/Plasma", "Endothelial", "Fibroblast", "Macrophage", "Mast", "Neutrophil", "SMC", "T cell", "Epithelial"]
mk_all = []
for ds in ["CSCC", "ADC_treat"]:
    m = pd.read_csv(os.path.join(DEC, "markers_%s.csv" % ds))
    m["compartment"] = m["cell_type"].replace({"Malignant": "Epithelial", "Normal epithelium": "Epithelial"})
    m = m[m["compartment"].isin(comps)].copy()
    m["rank"] = m.groupby("compartment")["avg_log2FC"].rank(ascending=False, method="first")
    mk_all.append(m[["compartment", "gene", "rank"]])
mk = pd.concat(mk_all).groupby(["compartment", "gene"])["rank"].mean().reset_index()

# z-score each gene across the 303 primary samples
prim_order = E["sample12"].tolist()
E = E.set_index("sample12").loc[prim_order]
Z = E[GENES].apply(lambda s: (s - s.mean()) / s.std(ddof=1))
marker_scores = pd.DataFrame(index=E.index)
marker_scores.index.name = "sample12"
prim_full = [c for c in expr.columns if c.endswith("-01")]
for c in comps:
    gs = mk[mk.compartment == c].sort_values("rank").head(50)["gene"].tolist()
    gs = [g for g in gs if g in expr.index]
    sub = expr.loc[gs, prim_full]
    zz = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0).fillna(0)
    zz.columns = prim_order
    marker_scores[c] = zz.mean(axis=0).reindex(E.index).values
    print("marker", c, len(gs))

# ================= assemble per-gene metrics =================
rows = []
cor_rows = []
var_rows = []
tme_rows = []
marker_rows = []

for g in GENES:
    out = {"gene": g}
    y = E[g]
    # CNV
    cv = C.set_index("sample12")[g].reindex(E.index)
    r, p, n = spearman(cv.values, y.values)
    out.update(cnv_rho=r, cnv_p=p, cnv_n=n)
    cor_rows.append(dict(gene=g, layer="CNV", feature="CNV", rho=r, p=p, n=n))
    # methylation promoter mean
    mv = M[g].reindex(E.index) if g in M.columns else pd.Series(np.nan, index=E.index)
    r, p, n = spearman(mv.values, y.values)
    out.update(methylation_rho=r, methylation_p=p, methylation_n=n,
               n_promoter_probes=int(pd.read_csv(os.path.join(ST, "v41_methylation_probes_9genes.csv")).query("gene == @g and is_promoter == True").shape[0]))
    cor_rows.append(dict(gene=g, layer="Promoter methylation", feature="promoter_beta", rho=r, p=p, n=n))
    # TME five scores
    for col, short in [("TME_Macrophage", "Macrophage"), ("TME_CAF", "CAF"), ("TME_Endothelial", "Endothelial"),
                       ("TME_Tcell", "T cell"), ("TME_Cytotoxic", "Cytotoxic")]:
        tv = T.set_index("sample12")[col].reindex(E.index)
        r, p, n = spearman(tv.values, y.values)
        out["tme_%s_rho" % short.replace(" ", "_").replace("/", "_")] = r
        out["tme_%s_p" % short.replace(" ", "_").replace("/", "_")] = p
        tme_rows.append(dict(gene=g, tme_score=short, rho=r, p=p, n=n))
    # 4-block variance decomposition
    dfv = pd.DataFrame({"y": y.values, "cnv": cv.values, "meth": mv.values, "mac": T.set_index("sample12")["TME_Macrophage"].reindex(E.index).values,
                        "caf": T.set_index("sample12")["TME_CAF"].reindex(E.index).values})
    dfv = dfv.dropna()
    def r2(X, yy):
        Xd = np.column_stack([np.ones(len(X)), X])
        beta = np.linalg.lstsq(Xd, yy, rcond=None)[0]
        resid = yy - Xd @ beta
        return 1 - np.sum(resid ** 2) / np.sum((yy - yy.mean()) ** 2)
    Xall = dfv[["cnv", "meth", "mac", "caf"]].values.astype(float)
    yy = dfv["y"].values.astype(float)
    full = r2(Xall, yy)
    n = len(dfv); k = 5
    adj = 1 - (1 - full) * (n - 1) / (n - k)
    pr2 = {}
    for j, block in enumerate(["cnv", "meth", "mac", "caf"]):
        keep = [x for x in range(4) if x != j]
        pr2[block] = full - r2(Xall[:, keep], yy)
    out.update(var_n=n, var_r2=full, var_adj_r2=adj, var_pr2_cnv=pr2["cnv"], var_pr2_methylation=pr2["meth"],
               var_pr2_macrophage=pr2["mac"], var_pr2_caf=pr2["caf"])
    var_rows.append(dict(gene=g, n=n, full_r2=full, adjusted_r2=adj, partial_r2_cnv=pr2["cnv"],
                         partial_r2_methylation=pr2["meth"], partial_r2_macrophage=pr2["mac"], partial_r2_caf=pr2["caf"]))
    # marker scores: SCC primary only (n=250)
    scc_ids = meta.loc[meta.histology == "SCC", "sample12"].tolist()
    for c in comps:
        sc = marker_scores.loc[scc_ids, c].values
        yy2 = E.loc[scc_ids, g].values
        r, p, n2 = spearman(sc, yy2)
        marker_rows.append(dict(gene=g, compartment=c, rho=r, p=p, n=n2, histology="SCC"))
    # store basic
    out["histology"] = "all303"
    rows.append(out)

# ================= miRNA correlations =================
mir = pd.read_csv(os.path.join(INP, "miRNA_HiSeq_gene.gz"), sep="\t", index_col=0)
mir_cols = [c for c in mir.columns if c.endswith("-01") and c[:12] in set(E.index)]
mir = mir[mir_cols]
mir.index.name = "miRNA_id"
mir.columns = [c[:12] for c in mir.columns]
mir = mir.loc[:, ~mir.columns.duplicated()]
common = [s for s in E.index if s in mir.columns]
print("miRNA samples:", len(common))
# rank transform
R = np.apply_along_axis(stats.rankdata, 1, mir[common].values.astype(float))
R = (R - R.mean(axis=1, keepdims=True)) / R.std(axis=1, ddof=1, keepdims=True)
R = np.nan_to_num(R)
mir_rows = []
for g in GENES:
    y = E.loc[common, g].values.astype(float)
    ry = stats.rankdata(y); ry = (ry - ry.mean()) / ry.std(ddof=1)
    rho = R @ ry / (len(y) - 1)
    # p via t distribution
    dfree = len(y) - 2
    tval = rho * np.sqrt(dfree / np.maximum(1 - rho ** 2, 1e-15))
    pval = 2 * stats.t.sf(np.abs(tval), dfree)
    # BH across all tested miRNAs for this gene
    qval = bh(pval)
    order = np.argsort(rho)
    # top negative with rho<0
    neg = [i for i in order if rho[i] < 0][:3]
    for rank, i in enumerate(neg, 1):
        mir_rows.append(dict(gene=g, rank_negative=rank, miRNA_id=mir.index[i], rho=float(rho[i]), p=float(pval[i]), fdr=float(qval[i]), n=len(y)))
    print("miRNA", g, "tested", len(rho), "top neg", mir.index[neg[0]], round(float(rho[neg[0]]), 3), float(qval[neg[0]]))

# save tables
summary = pd.DataFrame(rows)
summary.to_csv(os.path.join(ST, "v41_tcga_9genes_summary.csv"), index=False)
pd.DataFrame(tme_rows).to_csv(os.path.join(ST, "v41_tcga_9genes_tme_correlations.csv"), index=False)
pd.DataFrame(var_rows).to_csv(os.path.join(ST, "v41_tcga_9genes_variance_decomposition.csv"), index=False)
mkdf = pd.DataFrame(marker_rows)
mkdf["fdr"] = bh(mkdf["p"].fillna(1).values)
mkdf.to_csv(os.path.join(ST, "v41_tcga_9genes_scc_marker_correlations.csv"), index=False)
mirout = pd.DataFrame(mir_rows)
mirout.to_csv(os.path.join(ST, "v41_tcga_9genes_top_negative_mirna.csv"), index=False)
pd.DataFrame(cor_rows).to_csv(os.path.join(ST, "v41_tcga_9genes_correlations_long.csv"), index=False)
print(summary[["gene", "cnv_rho", "methylation_rho", "tme_Macrophage_rho", "tme_CAF_rho", "var_r2"]].round(3).to_string(index=False))
print(mirout.to_string(index=False))