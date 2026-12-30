# -*- coding: utf-8 -*-
"""Pairwise-complete Spearman miRNA correlations for the nine screen-positive genes plus ACTR2.

v41 ranked every miRNA across all 301 tumours after replacing missing values with zero,
which biased correlations for miRNAs measured in fewer tumours. Here each miRNA is
tested only in tumours with non-missing expression, requiring at least 100 paired
samples, and BH correction is applied within each gene across eligible miRNAs.
The top negative miRNA is the one with the smallest two-sided P among rho < 0.
"""
import os
import numpy as np
import pandas as pd
from scipy import stats

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
INP = os.path.join(BASE, "optimization_v4", "inputs")
V4 = os.path.join(BASE, "optimization_v4", "01_tcga_multiomics", "tables")
ST = os.path.join(BASE, "08_manuscript", "v44_high_density", "source_tables")
GENES = ["GSK3B", "ARPC1B", "PIK3CA", "ITGB1", "SLC38A7", "ARPC5", "PARD6B", "CTNNB1", "DHODH", "ACTR2"]


def bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, idx in enumerate(order[::-1], start=1):
        val = min(prev, p[idx] * n / (n - rank + 1))
        q[idx] = val
        prev = val
    return q


# Expression in the 303 primary tumours (-01 only)
expr = pd.read_csv(os.path.join(INP, "HiSeqV2.gz"), sep="\t", index_col=0)
prim_cols = [c for c in expr.columns if c.endswith("-01")]
assert len(prim_cols) == 303
E = expr.loc[GENES, prim_cols].T.copy()
E.index = [c[:12] for c in E.index]

# miRNA matrix restricted to the same 303 primary tumours
mir = pd.read_csv(os.path.join(INP, "miRNA_HiSeq_gene.gz"), sep="\t", index_col=0)
mir_cols = [c for c in mir.columns if c.endswith("-01") and c[:12] in set(E.index)]
mir = mir[mir_cols].copy()
mir.columns = [c[:12] for c in mir.columns]
mir = mir.loc[:, ~mir.columns.duplicated()]
print("miRNAs:", mir.shape, "primary tumours:", len(E))

# miRNA names when available from the legacy summary table
name_map = {}
for fname in ["table_miRNA_target_top_negative.csv", "table_miRNA_target_top.csv"]:
    p = os.path.join(V4, fname)
    if os.path.exists(p):
        d = pd.read_csv(p)
        for _, r in d[["miRNA_id", "miRNA_name"]].dropna().drop_duplicates().iterrows():
            name_map[r.miRNA_id] = r.miRNA_name

rows = []
full = []
for g in GENES:
    y = E[g].astype(float)
    out = []
    for mid, vals in mir.iterrows():
        x = vals.reindex(E.index).astype(float)
        ok = x.notna() & y.notna()
        n = int(ok.sum())
        if n < 100:
            continue
        r, p = stats.spearmanr(x[ok].values, y[ok].values)
        out.append((mid, n, float(r), float(p)))
    df = pd.DataFrame(out, columns=["miRNA_id", "n", "rho", "p"])
    df["fdr"] = bh(df["p"].values)
    df["gene"] = g
    full.append(df[["gene", "miRNA_id", "n", "rho", "p", "fdr"]])
    neg = df[df["rho"] < 0].sort_values(["p", "rho"]).head(5)
    for i, (_, r) in enumerate(neg.iterrows(), start=1):
        rows.append(dict(gene=g, rank_negative=i, miRNA_id=r["miRNA_id"],
                         miRNA_name=name_map.get(r["miRNA_id"], ""), rho=r["rho"],
                         p=r["p"], fdr=r["fdr"], n=int(r["n"])))

top = pd.DataFrame(rows)
full = pd.concat(full, ignore_index=True)
full.to_csv(os.path.join(ST, "v44_tcga_10genes_mirna_pairwise_full.csv"), index=False)
top.to_csv(os.path.join(ST, "v44_tcga_10genes_top_negative_mirna.csv"), index=False)
print("eligible miRNAs per gene:", full.groupby("gene").size().to_dict())
print(top[top["rank_negative"] == 1][["gene", "miRNA_id", "miRNA_name", "rho", "fdr", "n"]].round(4).to_string(index=False))