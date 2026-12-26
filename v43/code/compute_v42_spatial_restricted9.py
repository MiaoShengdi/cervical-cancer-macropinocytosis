# -*- coding: utf-8 -*-
"""v42 restricted-support (epithelial deciles 2-8) sensitivity for all nine screen-positive genes
and ACTR2 in the independent CSCC Stereo-seq section.

Reuses the exact harmonic-decile bootstrap and decile-fixed-effect OLS (HC3) functions of v41.
"""
import os
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy import stats

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
IND = os.path.join(BASE, "optimization_v8_public_validation", "results", "spatial_independent_validation")
ST = os.path.join(BASE, "08_manuscript", "v42_high_density", "source_tables")
GENES = ["GSK3B", "ARPC1B", "PIK3CA", "ITGB1", "SLC38A7", "ARPC5", "PARD6B", "CTNNB1", "DHODH", "ACTR2"]

m = mmread(os.path.join(IND, "ind_selected_counts.mtx")).tocsc()
genes = [x.strip() for x in open(os.path.join(IND, "ind_selected_genes.txt")) if x.strip()]
gidx = {g: i for i, g in enumerate(genes)}
spots = pd.read_csv(os.path.join(IND, "ind_spatial_spots.csv"))
# spot-level file provides deciles and module_Epithelial
sl = pd.read_csv(os.path.join(IND, "ind_spatial_spot_level.csv.gz"))[["spot_id", "nCount", "nFeature", "SpotType", "module_Epithelial"]]
d = spots[["spot_id"]].merge(sl, on="spot_id", how="left", validate="one_to_one")
assert len(d) == 7535 and d["SpotType"].notna().all()
d["epi_decile"] = pd.qcut(d["module_Epithelial"], 10, labels=False, duplicates="drop")
counts = pd.crosstab(d["epi_decile"], d["SpotType"])
assert counts.loc[0, "Malignant"] == 15 and counts.loc[0, "Normal"] == 739
assert counts.loc[9, "Malignant"] == 738 and counts.loc[9, "Normal"] == 16

lib = d["nCount"].values.astype(float)
X = np.log1p(m.T.toarray().astype(np.float32) / np.maximum(lib, 1.0)[:, None] * 10000.0)
is_mal = (d["SpotType"] == "Malignant").values
d["is_mal"] = is_mal.astype(float)
d["logc"] = np.log1p(d["nCount"].astype(float))
d["logf"] = np.log1p(d["nFeature"].astype(float))


def zvec(v):
    v = np.asarray(v, float)
    return (v - v.mean()) / (v.std(ddof=0) + 1e-12)


def harmonic_decile(dd, feat, deciles):
    sub = dd[dd.epi_decile.isin(deciles)]
    deltas, ws = [], []
    for dec in deciles:
        x = sub[sub.epi_decile == dec]
        mv = x.loc[x.is_mal == 1, feat].values
        nv = x.loc[x.is_mal == 0, feat].values
        deltas.append(mv.mean() - nv.mean())
        ws.append(len(mv) * len(nv) / (len(mv) + len(nv)))
    ws = np.array(ws, float)
    deltas = np.array(deltas, float)
    return float(np.sum(ws * deltas) / np.sum(ws))


def boot_harmonic(dd, feat, deciles, B=2000, seed=20261225):
    rng = np.random.default_rng(seed)
    strata = []
    for dec in deciles:
        x = dd[dd.epi_decile == dec]
        strata.append((x.loc[x.is_mal == 1, feat].values, x.loc[x.is_mal == 0, feat].values))
    vals = np.empty(B)
    for b in range(B):
        deltas, ws = [], []
        for mv, nv in strata:
            sm = rng.choice(mv, len(mv), replace=True)
            sn = rng.choice(nv, len(nv), replace=True)
            deltas.append(sm.mean() - sn.mean())
            ws.append(len(sm) * len(sn) / (len(sm) + len(sn)))
        vals[b] = np.sum(np.array(ws) * np.array(deltas)) / np.sum(ws)
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def ols_hc3(dd, feat, deciles):
    sub = dd[dd.epi_decile.isin(deciles)].copy()
    base_dec = min(deciles)
    dummies = []
    for dec in sorted([x for x in deciles if x != base_dec]):
        dummies.append((sub.epi_decile == dec).astype(float).values)
    Xd = np.column_stack([np.ones(len(sub)), sub.is_mal.values.astype(float), sub.logc.values, sub.logf.values] + dummies)
    y = sub[feat].values.astype(float)
    beta = np.linalg.lstsq(Xd, y, rcond=None)[0]
    resid = y - Xd @ beta
    n, k = Xd.shape
    bread = np.linalg.inv(Xd.T @ Xd)
    h = np.sum((Xd @ bread) * Xd, axis=1)
    adj = resid / np.maximum(1 - h, 1e-8)
    cov = bread @ (Xd.T @ (Xd * (adj ** 2)[:, None])) @ bread
    se = np.sqrt(np.diag(cov))
    tval = beta[1] / se[1]
    pval = 2 * stats.t.sf(abs(tval), df=n - k)
    return float(beta[1]), float(se[1]), float(pval), n


restricted = list(range(2, 9))
rows = []
for g in GENES:
    if g not in gidx:
        print("MISSING", g)
        continue
    d[g + "_z"] = zvec(X[:, gidx[g]])
    feat = g + "_z"
    h_res = harmonic_decile(d, feat, restricted)
    ci = boot_harmonic(d, feat, restricted)
    b, se, pval, nobs = ols_hc3(d, feat, restricted)
    rows.append(dict(gene=g, n_spots=len(d),
                     restricted_decile_harmonic=round(h_res, 4),
                     restricted_ci_low=round(ci[0], 4), restricted_ci_high=round(ci[1], 4),
                     restricted_ols_depth_decile_fe_beta=round(b, 4),
                     restricted_ols_se=round(se, 4), restricted_ols_p=float(pval),
                     restricted_n=nobs,
                     restricted_malignant=int((d.epi_decile.isin(restricted) & (d.is_mal == 1)).sum()),
                     restricted_normal=int((d.epi_decile.isin(restricted) & (d.is_mal == 0)).sum())))
out = pd.DataFrame(rows)
out.to_csv(os.path.join(ST, "v42_independent_spatial_restricted_9genes.csv"), index=False)
print(out[["gene", "restricted_decile_harmonic", "restricted_ci_low", "restricted_ci_high",
           "restricted_ols_depth_decile_fe_beta", "restricted_ols_se", "restricted_ols_p"]].round(4).to_string(index=False))