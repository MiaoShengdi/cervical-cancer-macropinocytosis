# -*- coding: utf-8 -*-
"""Nine-gene extension in the independent CSCC Stereo-seq section: unweighted/depth-weighted malignant-normal differences and epithelial-adjusted WLS."""
import os, numpy as np, pandas as pd
from scipy.io import mmread
from scipy.stats import t as tdist
from sklearn.linear_model import LogisticRegression

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
IND = os.path.join(BASE, "optimization_v8_public_validation", "results", "spatial_independent_validation")
ST = os.path.join(BASE, "08_manuscript", "v41_high_density", "source_tables")
GENES = ["GSK3B","ARPC1B","PIK3CA","ITGB1","SLC38A7","ARPC5","PARD6B","CTNNB1","DHODH","ACTR2"]

m = mmread(os.path.join(IND, "ind_selected_counts.mtx")).tocsc()
genes = [x.strip() for x in open(os.path.join(IND, "ind_selected_genes.txt")) if x.strip()]
gidx = {g: i for i, g in enumerate(genes)}
spots = pd.read_csv(os.path.join(IND, "ind_spatial_spots.csv"))
mods = pd.read_csv(os.path.join(IND, "ind_marker_module_scores.csv.gz"))
d = spots.merge(mods, on="spot_id", how="inner", validate="one_to_one")
assert len(d) == 7535
lib = d["nCount"].values.astype(float)
X = np.log1p(m.T.toarray().astype(np.float32) / np.maximum(lib, 1.0)[:, None] * 10000.0)
is_mal = (d["SpotType"] == "Malignant").values
logc = np.log1p(d["nCount"].values.astype(float)); logf = np.log1p(d["nFeature"].values.astype(float))
Xcov = np.column_stack([logc, logf]); Xcov = (Xcov - Xcov.mean(0)) / Xcov.std(0)
Xdesign = np.column_stack([Xcov, Xcov[:, 0] ** 2, Xcov[:, 1] ** 2, Xcov[:, 0] * Xcov[:, 1]])
clf = LogisticRegression(C=1.0, max_iter=5000, solver="lbfgs").fit(Xdesign, is_mal.astype(int))
p = clf.predict_proba(Xdesign)[:, 1]
w = np.where(is_mal, 1 - p, p); wn = w / w.mean()
def wmean(v, ww): return float(np.sum(v * ww) / np.sum(ww))
def zvec(v):
    v = np.asarray(v, float); return (v - v.mean()) / (v.std(ddof=0) + 1e-12)
def wls(y, Xc):
    Xd = np.column_stack([np.ones(len(y)), Xc])
    XtWX = Xd.T @ (Xd * wn[:, None]); beta = np.linalg.lstsq(XtWX, Xd.T @ (wn * y), rcond=None)[0]
    resid = y - Xd @ beta; n, k = Xd.shape
    cov = np.linalg.inv(XtWX) * (np.sum(wn * resid ** 2) / (n - k)); se = np.sqrt(np.diag(cov))
    return beta, se
rng = np.random.default_rng(20261225); B = 1000
idx_m = np.where(is_mal)[0]; idx_n = np.where(~is_mal)[0]
rows = []
for g in GENES:
    if g not in gidx:
        print("MISSING", g); continue
    z = zvec(X[:, gidx[g]])
    wd = wmean(z[idx_m], w[idx_m]) - wmean(z[idx_n], w[idx_n])
    boot = np.empty(B)
    for b in range(B):
        sm = rng.choice(idx_m, len(idx_m), replace=True); sn = rng.choice(idx_n, len(idx_n), replace=True)
        boot[b] = wmean(z[sm], w[sm]) - wmean(z[sn], w[sn])
    lo, hi = np.percentile(boot, [2.5, 97.5])
    b_epi, se_epi = wls(z, np.column_stack([is_mal.astype(float), d["Epithelial"].values]))
    tstat = b_epi[1] / se_epi[1]
    from scipy.stats import t as tdist2
    pval = 2 * tdist2.sf(abs(tstat), df=len(z) - 3)
    rows.append(dict(gene=g, n_spots=len(z), n_malignant=int(is_mal.sum()), n_normal=int((~is_mal).sum()),
        unweighted_diff=round(float(z[idx_m].mean() - z[idx_n].mean()), 4),
        depth_weighted_diff=round(wd, 4), ci_low=round(float(lo), 4), ci_high=round(float(hi), 4),
        wls_epithelial_beta=round(float(b_epi[1]), 4), wls_epithelial_se=round(float(se_epi[1]), 4),
        wls_epithelial_p=float(pval),
        mean_log1p_cp10k_mal=round(float(X[idx_m, gidx[g]].mean()), 4),
        mean_log1p_cp10k_nor=round(float(X[idx_n, gidx[g]].mean()), 4),
        detection_mal=round(float((m.toarray()[gidx[g], is_mal] > 0).mean()), 4),
        detection_nor=round(float((m.toarray()[gidx[g], ~is_mal] > 0).mean()), 4)))
out = pd.DataFrame(rows)
out.to_csv(os.path.join(ST, "v41_independent_spatial_9genes.csv"), index=False)
print(out[["gene","depth_weighted_diff","ci_low","ci_high","unweighted_diff","wls_epithelial_beta","wls_epithelial_p","detection_mal","detection_nor"]].to_string(index=False))