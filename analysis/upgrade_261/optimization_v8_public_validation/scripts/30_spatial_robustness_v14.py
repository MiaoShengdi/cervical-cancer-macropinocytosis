# v14 robustness module for the independent CSCC Stereo-seq section:
# (A) depth-overlap weighting and depth-stratified/restricted sensitivity for Malignant vs Normal;
# (B) reference-free marker-module scores and k = 6 neighbourhood validation with matched controls.
import os
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
IND = os.path.join(V8, 'results', 'spatial_independent_validation')
CANDS = ['ITGB1', 'ARPC1B', 'ACTR2']
FEATS = ['ITGB1_z', 'ARPC1B_z', 'ACTR2_z', 'MPscore_z']
rng = np.random.default_rng(20261224)

spots = pd.read_csv(os.path.join(IND, 'ind_spatial_spot_level.csv.gz'))
n = len(spots)
lib = spots['nCount'].values.astype(float)

# load selected counts and additional marker panel counts
m = mmread(os.path.join(IND, 'ind_selected_counts.mtx')).tocsr()
genes_sel = [x.strip() for x in open(os.path.join(IND, 'ind_selected_genes.txt')) if x.strip()]
gidx = {g: i for i, g in enumerate(genes_sel)}
em = mmread(os.path.join(IND, 'ind_marker_panel_counts.mtx')).tocsr()
genes_em = [x.strip() for x in open(os.path.join(IND, 'ind_marker_panel_genes.txt')) if x.strip()]
eidx = {g: i for i, g in enumerate(genes_em)}
raw_cache = {}
def raw_row(g):
    if g not in raw_cache:
        if g in gidx:
            raw_cache[g] = np.asarray(m[gidx[g], :].todense()).ravel().astype(float)
        elif g in eidx:
            raw_cache[g] = np.asarray(em[eidx[g], :].todense()).ravel().astype(float)
        else:
            raise KeyError(g)
    return raw_cache[g]
def zrow(g):
    v = np.log1p(raw_row(g) / np.maximum(lib, 1.0) * 10000.0)
    return (v - v.mean()) / (v.std(ddof=0) + 1e-12)

# ---------- A. depth-overlap weighting / stratified sensitivity ----------
is_mal = (spots['SpotType'] == 'Malignant').values
is_nor = (spots['SpotType'] == 'Normal').values
logc = np.log1p(spots['nCount'].values.astype(float))
logf = np.log1p(spots['nFeature'].values.astype(float))
Xcov = np.column_stack([logc, logf])
Xcov = (Xcov - Xcov.mean(0)) / Xcov.std(0)
Xdesign = np.column_stack([Xcov, Xcov[:, 0] ** 2, Xcov[:, 1] ** 2, Xcov[:, 0] * Xcov[:, 1]])
y = is_mal.astype(int)
clf = LogisticRegression(C=1.0, max_iter=5000, solver='lbfgs')
clf.fit(Xdesign, y)
p = clf.predict_proba(Xdesign)[:, 1]
w = np.where(is_mal, 1.0 - p, p)  # overlap weights
print('propensity overlap: p range', round(p.min(), 3), round(p.max(), 3),
      'n overlapping (0.1<p<0.9)', int(((p > 0.1) & (p < 0.9)).sum()))

def wmean(v, ww):
    return float(np.sum(v * ww) / np.sum(ww))
def ess(ww):
    return float(np.sum(ww) ** 2 / np.sum(ww ** 2))
def smd(a, b, wa=None, wb=None):
    if wa is None: wa = np.ones_like(a); wb = np.ones_like(b)
    ma = wmean(a, wa); mb = wmean(b, wb)
    va = float(np.sum(wa * (a - ma) ** 2) / np.sum(wa))
    vb = float(np.sum(wb * (b - mb) ** 2) / np.sum(wb))
    return (ma - mb) / np.sqrt((va + vb) / 2 + 1e-12)

cov_rows = []
for name, v in [('log_nCount', logc), ('log_nFeature', logf)]:
    cov_rows.append(dict(covariate=name,
                         smd_unweighted=smd(v[is_mal], v[is_nor]),
                         smd_overlap_weighted=smd(v[is_mal], v[is_nor], w[is_mal], w[is_nor]),
                         mean_malignant=float(v[is_mal].mean()), mean_normal=float(v[is_nor].mean()),
                         weighted_mean_malignant=wmean(v[is_mal], w[is_mal]),
                         weighted_mean_normal=wmean(v[is_nor], w[is_nor])))
pd.DataFrame(cov_rows).to_csv(os.path.join(IND, 'ind_depth_overlap_covariate_balance.csv'), index=False)

ow_rows = []
B = 1000
idx_m = np.where(is_mal)[0]; idx_n = np.where(is_nor)[0]
for feat in FEATS:
    v = spots[feat].values.astype(float)
    raw_diff = wmean(v[idx_m], np.ones(len(idx_m))) - wmean(v[idx_n], np.ones(len(idx_n)))
    wd = wmean(v[idx_m], w[idx_m]) - wmean(v[idx_n], w[idx_n])
    boot = []
    for b in range(B):
        sm = rng.choice(idx_m, len(idx_m), replace=True)
        sn = rng.choice(idx_n, len(idx_n), replace=True)
        boot.append(wmean(v[sm], w[sm]) - wmean(v[sn], w[sn]))
    ow_rows.append(dict(feature=feat, n_malignant=int(is_mal.sum()), n_normal=int(is_nor.sum()),
                        unweighted_diff=float(raw_diff), weighted_diff=float(wd),
                        ci_low=float(np.percentile(boot, 2.5)), ci_high=float(np.percentile(boot, 97.5)),
                        ess_malignant=ess(w[idx_m]), ess_normal=ess(w[idx_n])))
pd.DataFrame(ow_rows).to_csv(os.path.join(IND, 'ind_depth_overlap_weighting.csv'), index=False)
print('overlap-weighted differences:')
print(pd.DataFrame(ow_rows).round(4).to_string(index=False))

# decile-stratified permutation test
bins = pd.qcut(spots['nCount'], q=10, labels=False, duplicates='drop')
strat_rows = []
for feat in FEATS:
    v = spots[feat].values.astype(float)
    def stat(labels):
        num = 0.0; den = 0.0
        for b in np.unique(bins):
            q = (bins == b)
            a = v[q & labels]; c = v[q & ~labels]
            if len(a) < 2 or len(c) < 2: continue
            h = len(a) * len(c) / (len(a) + len(c))
            num += h * (a.mean() - c.mean()); den += h
        return num / den if den > 0 else np.nan
    obs = stat(is_mal)
    perm = np.empty(500)
    for b in range(500):
        lab = is_mal.copy()
        for bb in np.unique(bins):
            q = np.where(bins == bb)[0]
            lab[q] = rng.permutation(lab[q])
        perm[b] = stat(lab)
    pval = float((1 + np.sum(np.abs(perm) >= abs(obs))) / (500 + 1))
    strat_rows.append(dict(feature=feat, stratified_diff=float(obs), perm_p=pval))
pd.DataFrame(strat_rows).to_csv(os.path.join(IND, 'ind_depth_stratified_permutation.csv'), index=False)
print('depth-stratified permutation:')
print(pd.DataFrame(strat_rows).round(4).to_string(index=False))

# restricted to a common depth window (5,000-15,000 UMI, both groups represented)
mask = (spots['nCount'].between(5000, 15000)).values
sub_idx = np.where(mask)[0]
sub_m = sub_idx[is_mal[sub_idx]]; sub_n = sub_idx[is_nor[sub_idx]]
restrict_rows = []
for feat in FEATS:
    v = spots[feat].values.astype(float)
    a = v[sub_m]; c = v[sub_n]
    obs = a.mean() - c.mean()
    perm = np.empty(500)
    pool = np.concatenate([a, c])
    for b in range(500):
        lab = rng.permutation(len(pool))
        perm[b] = pool[lab[:len(a)]].mean() - pool[lab[len(a):]].mean()
    pval = float((1 + np.sum(np.abs(perm) >= abs(obs))) / (500 + 1))
    restrict_rows.append(dict(feature=feat, n_malignant=len(a), n_normal=len(c),
                              mean_malignant=float(a.mean()), mean_normal=float(c.mean()),
                              diff=float(obs), perm_p=pval))
pd.DataFrame(restrict_rows).to_csv(os.path.join(IND, 'ind_depth_restricted_5k15k.csv'), index=False)
print('depth-restricted 5k-15k:')
print(pd.DataFrame(restrict_rows).round(4).to_string(index=False))

# ---------- B. marker-module scores and spatial neighbourhood ----------
PANELS = {
    'Macrophage': ['CD68','C1QA','C1QB','CD163','LYZ','CSF1R','FCGR3A','MSR1','MRC1','ITGAM','CD14','AIF1'],
    'DC': ['CD1C','CLEC9A','LAMP3','ITGAX','BATF3','FLT3','CD83','CCR7'],
    'CAF': ['COL1A1','COL1A2','DCN','LUM','MMP11','POSTN','FAP','PDGFRB','ACTA2','COL3A1','CTHRC1','SFRP2'],
    'Epithelial': ['EPCAM','KRT5','KRT14','KRT17','KRT19','TP63','KRT6A','KRT13','KRT4'],
    'T cell': ['CD3D','CD3E','CD2','TRAC','CD4','CD8A'],
    'Endothelial': ['PECAM1','VWF','CDH5','CLDN5','PLVAP'],
}
mod = pd.DataFrame({'spot_id': spots['spot_id']})
avail = {}
for name, gl in PANELS.items():
    pp = [g for g in gl if g in gidx or g in eidx]
    avail[name] = pp
    Z = np.column_stack([zrow(g) for g in pp])
    sc = Z.mean(axis=1)
    mod[name] = sc
    spots['module_' + name] = sc
    print('module', name, 'genes', len(pp), 'score range', round(sc.min(), 2), round(sc.max(), 2))
mod.to_csv(os.path.join(IND, 'ind_marker_module_scores.csv.gz'), index=False,
           compression='gzip')

# correlations candidate vs module scores
cor_rows = []
for scope, mask_scope in [('all_spots', np.ones(n, bool)), ('malignant', is_mal), ('normal', is_nor)]:
    for feat in CANDS + ['MPscore']:
        fv = spots[feat + '_z'].values
        for name in PANELS:
            mv = spots['module_' + name].values
            rho, pv = spearmanr(fv[mask_scope], mv[mask_scope])
            cor_rows.append(dict(scope=scope, feature=feat, module=name, n=int(mask_scope.sum()),
                                 spearman_rho=float(rho), p=float(pv)))
pd.DataFrame(cor_rows).to_csv(os.path.join(IND, 'ind_marker_module_correlations.csv'), index=False)

# k = 6 neighbourhood module scores
coords = spots[['x', 'y']].values.astype(float)
tree = cKDTree(coords)
dist, inds = tree.query(coords, k=7)
neigh = [[int(j) for j in inds[i] if int(j) != i][:6] for i in range(n)]
for name in PANELS:
    arr = spots['module_' + name].values.astype(float)
    spots['neigh_module_' + name] = [arr[idx].mean() if len(idx) else np.nan for idx in neigh]

def split_hl(feat):
    if feat == 'ITGB1':
        raw = raw_row('ITGB1')
        return raw > 0, raw <= 0, 'detected_vs_undetected'
    z = spots[feat + '_z'].values.astype(float)
    q75, q25 = np.nanpercentile(z, 75), np.nanpercentile(z, 25)
    return z >= q75, z <= q25, 'top_vs_bottom_quartile'

def bh(p):
    p = np.asarray(p, float); nn = len(p); order = np.argsort(p); q = np.empty(nn); prev = 1.0
    for rank in range(nn - 1, -1, -1):
        i = order[rank]; prev = min(prev, p[i] * nn / (rank + 1)); q[i] = prev
    return np.clip(q, 0, 1)

niche_rows = []
nperm = 1000
for feat in CANDS + ['MPscore']:
    high, low, rule = split_hl(feat)
    nh, nl = int(high.sum()), int(low.sum())
    for name in PANELS:
        nf = spots['neigh_module_' + name].values.astype(float)
        obs = float(nf[high].mean() - nf[low].mean())
        perm = np.empty(nperm)
        for b in range(nperm):
            sel = rng.permutation(n)
            perm[b] = nf[sel[:nh]].mean() - nf[sel[nh:nh + nl]].mean()
        pval = float((1 + np.sum(np.abs(perm) >= abs(obs))) / (nperm + 1))
        niche_rows.append(dict(candidate=feat, module=name, threshold_rule=rule, n_high=nh, n_low=nl,
                               mean_neigh_high=float(nf[high].mean()), mean_neigh_low=float(nf[low].mean()),
                               diff=obs, perm_p=pval))
niche = pd.DataFrame(niche_rows)
niche['bh_q_all'] = bh(niche['perm_p'].values)
niche.to_csv(os.path.join(IND, 'ind_marker_module_niche.csv'), index=False)
print('\nmarker-module niche (key):')
print(niche[niche['module'].isin(['Macrophage','DC','CAF','Epithelial'])].round(3).to_string(index=False))

# matched-control negative controls for 4 modules x 3 candidates (12 tests)
ctrls = pd.read_csv(os.path.join(IND, 'ind_matched_controls.csv'))
mc_rows = []
for feat in CANDS:
    high, low, rule = split_hl(feat)
    sparse_rule = (rule == 'detected_vs_undetected')
    for name in ['Macrophage', 'DC', 'CAF', 'Epithelial']:
        nf = spots['neigh_module_' + name].values.astype(float)
        obs = float(nf[high].mean() - nf[low].mean())
        cd = []
        for g in ctrls.loc[ctrls['candidate'] == feat, 'control_gene']:
            if g not in gidx: continue
            raw = raw_row(g)
            if sparse_rule:
                h = raw > 0; l = raw <= 0
            else:
                v = np.log1p(raw / np.maximum(lib, 1.0) * 10000.0)
                z = (v - v.mean()) / (v.std(ddof=0) + 1e-12)
                h = z >= np.percentile(z, 75); l = z <= np.percentile(z, 25)
            cd.append(float(nf[h].mean() - nf[l].mean()))
        cd = np.asarray(cd, float)
        mc_rows.append(dict(candidate=feat, module=name, n_controls=len(cd),
                            observed_diff=obs, control_mean=float(cd.mean()),
                            control_q025=float(np.percentile(cd, 2.5)), control_q975=float(np.percentile(cd, 97.5)),
                            empirical_p_greater=float((1 + np.sum(cd >= obs)) / (len(cd) + 1)),
                            empirical_p_less=float((1 + np.sum(cd <= obs)) / (len(cd) + 1)),
                            empirical_p_two_sided=float((1 + np.sum(np.abs(cd) >= abs(obs))) / (len(cd) + 1))))
mc = pd.DataFrame(mc_rows)
mc['bh_q_two_sided'] = bh(mc['empirical_p_two_sided'].values)
mc.to_csv(os.path.join(IND, 'ind_marker_module_matched_controls.csv'), index=False)
print('\nmarker-module matched controls:')
print(mc.round(3).to_string(index=False))

spots.to_csv(os.path.join(IND, 'ind_spatial_spot_level.csv.gz'), index=False)
print('\nDONE v14 spatial robustness analysis; spots', len(spots))