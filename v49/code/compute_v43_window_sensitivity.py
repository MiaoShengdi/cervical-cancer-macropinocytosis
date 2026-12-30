# -*- coding: utf-8 -*-
"""v43 epithelial-overlap window sensitivity and restricted unweighted-decile-mean fix.

Uses the independent CSCC Stereo-seq spot-level matrix, exactly as compute_v42_spatial_restricted9.py.
Outputs v43_epithelial_window_sensitivity.csv (Table S48) and corrects the
restricted_unweighted_decile_mean column of v41_epithelial_restricted_overlap.csv, which
had been filled with the MPscore value for all four features.
"""
import os
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy import stats

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
IND = os.path.join(BASE, "optimization_v8_public_validation", "results", "spatial_independent_validation")
ST = os.path.join(BASE, "08_manuscript", "v43_high_density", "source_tables")
GENES = ["GSK3B", "ARPC1B", "PIK3CA", "ITGB1", "SLC38A7", "ARPC5", "PARD6B", "CTNNB1", "DHODH", "ACTR2"]
WINDOWS = {
    "2-5": list(range(2, 6)),
    "2-6": list(range(2, 7)),
    "2-7": list(range(2, 8)),
    "2-8": list(range(2, 9)),
    "3-8": list(range(3, 9)),
}
B = 2000
SEED = 20261225

m = mmread(os.path.join(IND, "ind_selected_counts.mtx")).tocsc()
genes = [x.strip() for x in open(os.path.join(IND, "ind_selected_genes.txt")) if x.strip()]
gidx = {g: i for i, g in enumerate(genes)}
spots = pd.read_csv(os.path.join(IND, "ind_spatial_spots.csv"))
sl = pd.read_csv(os.path.join(IND, "ind_spatial_spot_level.csv.gz"))
need = ["spot_id", "nCount", "nFeature", "SpotType", "module_Epithelial", "MPscore_z"]
assert all(c in sl.columns for c in need), [c for c in need if c not in sl.columns]
sl = sl[need]
d = spots[["spot_id"]].merge(sl, on="spot_id", how="left", validate="one_to_one")
assert len(d) == 7535 and d["SpotType"].notna().all()
d["epi_decile"] = pd.qcut(d["module_Epithelial"], 10, labels=False, duplicates="drop")
counts = pd.crosstab(d["epi_decile"], d["SpotType"])
assert counts.loc[0, "Malignant"] == 15 and counts.loc[0, "Normal"] == 739
assert counts.loc[9, "Malignant"] == 738 and counts.loc[9, "Normal"] == 16

lib = d["nCount"].values.astype(float)
X = np.log1p(m.T.toarray().astype(np.float32) / np.maximum(lib, 1.0)[:, None] * 10000.0)
d["is_mal"] = (d["SpotType"] == "Malignant").astype(float).values
d["logc"] = np.log1p(d["nCount"].astype(float))
d["logf"] = np.log1p(d["nFeature"].astype(float))

def zvec(v):
    v = np.asarray(v, float)
    return (v - v.mean()) / (v.std(ddof=0) + 1e-12)

for g in GENES:
    d[g + "_z"] = zvec(X[:, gidx[g]])

def harmonic_and_ci(dd, feat, deciles, B=2000, seed=SEED):
    strata = []
    for dec in deciles:
        x = dd[dd.epi_decile == dec]
        mv = x.loc[x.is_mal == 1, feat].values
        nv = x.loc[x.is_mal == 0, feat].values
        strata.append((mv, nv))
    deltas, ws = [], []
    for mv, nv in strata:
        deltas.append(mv.mean() - nv.mean())
        ws.append(len(mv) * len(nv) / (len(mv) + len(nv)))
    estimate = float(np.sum(np.array(ws) * np.array(deltas)) / np.sum(ws))
    rng = np.random.default_rng(seed)
    vals = np.empty(B)
    for b in range(B):
        bd, bw = [], []
        for mv, nv in strata:
            sm = rng.choice(mv, len(mv), replace=True)
            sn = rng.choice(nv, len(nv), replace=True)
            bd.append(sm.mean() - sn.mean())
            bw.append(len(sm) * len(sn) / (len(sm) + len(sn)))
        vals[b] = np.sum(np.array(bw) * np.array(bd)) / np.sum(bw)
    return estimate, float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))

def ols_hc3(dd, feat, deciles):
    sub = dd[dd.epi_decile.isin(deciles)].copy()
    base_dec = min(deciles)
    dummies = [(sub.epi_decile == dec).astype(float).values for dec in sorted(deciles) if dec != base_dec]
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

rows = []
for g in GENES + ["MPscore"]:
    feat = (g + "_z") if g != "MPscore" else "MPscore_z"
    for wname, decs in WINDOWS.items():
        sub = d[d.epi_decile.isin(decs)]
        deltas = []
        for dec in decs:
            x = sub[sub.epi_decile == dec]
            deltas.append(x.loc[x.is_mal == 1, feat].mean() - x.loc[x.is_mal == 0, feat].mean())
        h, lo, hi = harmonic_and_ci(d, feat, decs)
        b, se, p, n = ols_hc3(d, feat, decs)
        rows.append(dict(
            gene=g, window=wname, deciles="%d-%d" % (min(decs), max(decs)),
            n_malignant=int((sub.is_mal == 1).sum()), n_normal=int((sub.is_mal == 0).sum()),
            harmonic=round(h, 4), harmonic_ci_low=round(lo, 4), harmonic_ci_high=round(hi, 4),
            unweighted_decile_mean=round(float(np.mean(deltas)), 4),
            ols_beta=round(b, 4), ols_se=round(se, 4), ols_p=float(p),
        ))

out = pd.DataFrame(rows)
out_path = os.path.join(ST, "v43_epithelial_window_sensitivity.csv")
out.to_csv(out_path, index=False)
print("saved", out_path, out.shape)

# Fix restricted_unweighted_decile_mean in the v41 restricted-overlap source table.
p = os.path.join(ST, "v41_epithelial_restricted_overlap.csv")
s6 = pd.read_csv(p)
fixmap = out[out.window == "2-8"].set_index("gene")["unweighted_decile_mean"].to_dict()
for i, r in s6.iterrows():
    g = str(r["feature"]).replace("_z", "")
    s6.loc[i, "restricted_unweighted_decile_mean"] = fixmap[g]
s6.to_csv(p, index=False)
print(s6[["feature", "restricted_decile_harmonic", "restricted_unweighted_decile_mean"]].to_string(index=False))