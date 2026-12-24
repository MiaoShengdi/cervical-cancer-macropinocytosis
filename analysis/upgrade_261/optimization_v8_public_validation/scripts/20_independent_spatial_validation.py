# Independent CSCC Stereo-seq validation (Science Data Bank DOI 10.57760/sciencedb.11624)
# - 9-compartment marker-constrained NNLS using the same reference as GSE208654 maps
# - candidate-high spatial niche and expression-matched negative controls
# - orthogonal validation against the authors' published SpotMap labels
import os
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.optimize import nnls
from scipy.spatial import cKDTree
from scipy.stats import spearmanr, mannwhitneyu

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
OUT = os.path.join(V8, 'results', 'spatial_independent_validation')
os.makedirs(OUT, exist_ok=True)
TYPES9 = ['B/Plasma','Endothelial','Fibroblast','Macrophage','Mast','Neutrophil','SMC','T cell','Epithelial']
CANDS = ['ITGB1','ARPC1B','ACTR2']
rng = np.random.default_rng(20261224)

# 1) load exported counts and metadata
print('loading independent spatial matrix...')
m = mmread(os.path.join(OUT, 'ind_selected_counts.mtx')).tocsr()
genes = [x.strip() for x in open(os.path.join(OUT, 'ind_selected_genes.txt')) if x.strip()]
spots = pd.read_csv(os.path.join(OUT, 'ind_spatial_spots.csv'))
spot_ids = [x.strip() for x in open(os.path.join(OUT, 'ind_selected_spots.txt')) if x.strip()]
assert list(spots['spot_id'].astype(str)) == spot_ids
assert m.shape == (len(genes), len(spots)), (m.shape, len(genes), len(spots))
print('matrix:', m.shape, 'nnz:', m.nnz)

# normalized log expression (spots x genes) for selected genes, using total UMI per spot
lib = spots['nCount'].values.astype(float)
print('total UMI per spot: median', int(np.median(lib)), 'range', int(lib.min()), '-', int(lib.max()))
X = np.log1p(m.T.toarray().astype(float) / np.maximum(lib, 1.0)[:, None] * 10000.0)
gidx = {g: i for i, g in enumerate(genes)}
for g in CANDS:
    assert g in gidx, g

# 2) score z-scores
for g in CANDS:
    v = X[:, gidx[g]]
    spots[g + '_z'] = (v - v.mean()) / (v.std(ddof=0) + 1e-12)
mp_genes = [x.strip() for x in open(os.path.join(OUT, 'MP_genes_present_in_reference.txt')) if x.strip()]
mp_present = [g for g in mp_genes if g in gidx]
print('MP genes present:', len(mp_present), 'of', len(mp_genes))
Zmp = np.zeros((len(spots), len(mp_present)))
for j, g in enumerate(mp_present):
    v = X[:, gidx[g]]
    Zmp[:, j] = (v - v.mean()) / (v.std(ddof=0) + 1e-12)
mp_raw = Zmp.mean(axis=1)
spots['MPscore_z'] = (mp_raw - mp_raw.mean()) / (mp_raw.std(ddof=0) + 1e-12)
print('MPscore z range:', round(spots['MPscore_z'].min(),3), round(spots['MPscore_z'].max(),3))

# 3) 9-compartment marker-constrained NNLS
S = pd.read_csv(os.path.join(OUT, 'reference_9comp_pseudobulk.csv.gz'), index_col=0)
markers = [x.strip() for x in open(os.path.join(V8, 'data', 'independent_spatial', 'scidb11624', 'deconv_marker_genes.txt')) if x.strip()]
sel = [g for g in markers if g in S.index and g in gidx]
S = S.loc[sel, TYPES9]
print('NNLS marker genes:', len(sel), 'reference:', S.shape)
scale = S.max(axis=1).values.astype(float)
scale[scale < 1e-6] = 1.0
S_scaled = S.values / scale[:, None]
col_idx = np.array([gidx[g] for g in sel])
y_all = X[:, col_idx] / scale[None, :]  # spots x markers, scaled
props = np.zeros((len(spots), len(TYPES9)), dtype=float)
for i in range(len(spots)):
    w, _ = nnls(S_scaled, y_all[i])
    s = w.sum()
    if s > 1e-9:
        w = w / s
    else:
        w = np.ones(len(TYPES9)) / len(TYPES9)
    props[i] = w
for j, t in enumerate(TYPES9):
    spots['prop_' + t] = props[:, j]
print('mean deconv proportions:', {t: round(float(spots['prop_' + t].mean()), 3) for t in TYPES9})
spots[['prop_' + t for t in TYPES9]].mean().to_csv(os.path.join(OUT, 'ind_mean_proportions.csv'))

# 4) deconvolution QC against published SpotMap labels
key_map = [('Epithelial', 'Squamous'), ('Fibroblast', 'Fibroblast'), ('Macrophage', 'Macro'),
           ('Endothelial', 'Endothelial'), ('T cell', 'CD4.T'), ('B/Plasma', 'B')]
qc_rows = []
mean_rows = []
for comp, lab in key_map:
    ind = (spots['SpotMap'].astype(str) == lab).astype(float)
    rho, p = spearmanr(spots['prop_' + comp], ind)
    qc_rows.append(dict(compartment=comp, spotmap_label=lab, n_labeled=int(ind.sum()),
                        mean_prop_in_labeled=float(spots.loc[ind == 1, 'prop_' + comp].mean()),
                        mean_prop_other=float(spots.loc[ind == 0, 'prop_' + comp].mean()),
                        spearman_rho=rho, p=p))
    for lab2 in sorted(spots['SpotMap'].dropna().astype(str).unique()):
        q = spots['SpotMap'].astype(str) == lab2
        mean_rows.append(dict(compartment=comp, spotmap_label=lab2, n=int(q.sum()),
                              mean_prop=float(spots.loc[q, 'prop_' + comp].mean())))
pd.DataFrame(qc_rows).to_csv(os.path.join(OUT, 'ind_deconv_vs_spotmap_qc.csv'), index=False)
pd.DataFrame(mean_rows).to_csv(os.path.join(OUT, 'ind_deconv_vs_spotmap_mean_props.csv'), index=False)
print('\nQC vs published SpotMap:')
print(pd.DataFrame(qc_rows).round(3).to_string(index=False))

# 5) expression by published SpotType and SpotMap
grp_rows = []
for feat in CANDS + ['MPscore']:
    col = feat + '_z'
    for s_type in ['Normal', 'Malignant']:
        v = spots.loc[spots['SpotType'] == s_type, col]
        grp_rows.append(dict(feature=feat, grouping='SpotType', group=s_type, n=len(v),
                             mean=float(v.mean()), median=float(v.median())))
    a = spots.loc[spots['SpotType'] == 'Malignant', col]
    b = spots.loc[spots['SpotType'] == 'Normal', col]
    p = mannwhitneyu(a, b, alternative='two-sided').pvalue if len(a) and len(b) else np.nan
    grp_rows.append(dict(feature=feat, grouping='SpotType', group='Malignant_vs_Normal_P', n=len(spots),
                         mean=np.nan, median=np.nan, p=p))
    top_labels = ['Squamous','Fibroblast','Endothelial','Macro','DC','B','CD4.T']
    for lab in top_labels:
        v = spots.loc[spots['SpotMap'].astype(str) == lab, col]
        if len(v):
            grp_rows.append(dict(feature=feat, grouping='SpotMap', group=lab, n=len(v),
                                 mean=float(v.mean()), median=float(v.median())))
pd.DataFrame(grp_rows).to_csv(os.path.join(OUT, 'ind_expression_by_annotation.csv'), index=False)

# 6) spatial neighborhood (k=6 nearest spots on the 100-um grid)
coords = spots[['x', 'y']].values.astype(float)
tree = cKDTree(coords)
k = 6
dist, inds = tree.query(coords, k=k + 1)
neigh = []
for i in range(len(spots)):
    js = [int(j) for j in inds[i] if int(j) != i][:k]
    neigh.append(js)
print('\nneighbor distance summary (units):', np.round(np.percentile(dist[:, 1:], [0, 50, 100]), 1))
P = spots[['prop_' + t for t in TYPES9]].values.astype(float)
for t in TYPES9:
    nf = np.array([P[idx, TYPES9.index(t)].mean() if len(idx) else np.nan for idx in neigh])
    spots['neigh_' + t] = nf

# author SpotMap binary neighbor fractions
for lab, name in [('Squamous', 'Squamous'), ('Fibroblast', 'Fibroblast'), ('Macro', 'Macrophage'), ('Endothelial', 'Endothelial')]:
    is_lab = (spots['SpotMap'].astype(str) == lab).astype(float).values
    nf = np.array([is_lab[idx].mean() if len(idx) else np.nan for idx in neigh])
    spots['spotmap_neigh_' + name] = nf

# 7) candidate-high niche vs low, permutation P
def split_high_low(feat):
    """Sparse genes (75th percentile = 0): detected vs undetected; otherwise top vs bottom quartile."""
    if feat in gidx:
        raw = X[:, gidx[feat]].astype(float)
        if np.nanpercentile(raw, 75) <= 0:
            return raw > 0, raw <= 0, 'detected_vs_undetected'
        z = (raw - raw.mean()) / (raw.std(ddof=0) + 1e-12)
        q75, q25 = np.nanpercentile(z, 75), np.nanpercentile(z, 25)
        return z >= q75, z <= q25, 'top_vs_bottom_quartile'
    z = spots[feat + '_z'].values.astype(float)
    q75, q25 = np.nanpercentile(z, 75), np.nanpercentile(z, 25)
    return z >= q75, z <= q25, 'top_vs_bottom_quartile'

niche_rows = []
nperm = 1000
targets = ['Fibroblast', 'Macrophage', 'Epithelial', 'Endothelial', 'T cell']
for feat in CANDS + ['MPscore']:
    high, low, rule = split_high_low(feat)
    nh, nl = int(high.sum()), int(low.sum())
    print('split', feat, rule, 'n_high', nh, 'n_low', nl)
    for t in targets:
        nf = spots['neigh_' + t].values.astype(float)
        obs = float(nf[high].mean() - nf[low].mean())
        perm = np.empty(nperm)
        for b in range(nperm):
            selp = rng.permutation(len(spots))
            hi = selp[:nh]; lo = selp[nh:nh + nl]
            perm[b] = nf[hi].mean() - nf[lo].mean()
        p_perm = float((1 + np.sum(np.abs(perm) >= abs(obs))) / (nperm + 1))
        niche_rows.append(dict(candidate=feat, neighbor_type=t, threshold_rule=rule, n_high=nh, n_low=nl,
                               mean_neigh_high=float(nf[high].mean()), mean_neigh_low=float(nf[low].mean()),
                               diff=obs, perm_p=p_perm))
niche = pd.DataFrame(niche_rows)
# BH within candidate across 5 compartments? also global across all 20 tests reported separately
# BH function

def bh(p):
    p = np.asarray(p, dtype=float); n = len(p); order = np.argsort(p); q = np.empty(n)
    prev = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]
        prev = min(prev, p[i] * n / (rank + 1))
        q[i] = prev
    return np.clip(q, 0, 1)
niche['bh_q_all'] = bh(niche['perm_p'].values)
niche.to_csv(os.path.join(OUT, 'ind_spatial_niche_neighborhood.csv'), index=False)
print('\nIndependent niche (permutation):')
print(niche[niche['neighbor_type'].isin(['Fibroblast','Macrophage','Epithelial'])].round(3).to_string(index=False))

# 8) expression-matched negative controls
ctrls = pd.read_csv(os.path.join(OUT, 'ind_matched_controls.csv'))
mc_rows = []
for feat in CANDS:
    high, low, rule = split_high_low(feat)
    sparse_rule = rule == 'detected_vs_undetected'
    for t in targets:
        nf = spots['neigh_' + t].values.astype(float)
        obs = float(nf[high].mean() - nf[low].mean())
        ctrl_diffs = []
        for g in ctrls.loc[ctrls['candidate'] == feat, 'control_gene']:
            if g not in gidx:
                continue
            v = X[:, gidx[g]].astype(float)
            if sparse_rule:
                h = v > 0; l = v <= 0
                if h.sum() < 20 or l.sum() < 20:
                    continue
            else:
                z = (v - v.mean()) / (v.std(ddof=0) + 1e-12)
                qh, ql = np.nanpercentile(z, 75), np.nanpercentile(z, 25)
                h = z >= qh; l = z <= ql
            ctrl_diffs.append(float(nf[h].mean() - nf[l].mean()))
        ctrl_diffs = np.asarray(ctrl_diffs, dtype=float)
        p_greater = float((1 + np.sum(ctrl_diffs >= obs)) / (len(ctrl_diffs) + 1))
        p_less = float((1 + np.sum(ctrl_diffs <= obs)) / (len(ctrl_diffs) + 1))
        p_two = float((1 + np.sum(np.abs(ctrl_diffs) >= abs(obs))) / (len(ctrl_diffs) + 1))
        mc_rows.append(dict(candidate=feat, neighbor_type=t, n_controls=len(ctrl_diffs),
                            observed_diff=obs, control_mean=float(ctrl_diffs.mean()),
                            control_sd=float(ctrl_diffs.std(ddof=1)),
                            control_q025=float(np.percentile(ctrl_diffs, 2.5)),
                            control_q975=float(np.percentile(ctrl_diffs, 97.5)),
                            empirical_p_greater=p_greater, empirical_p_less=p_less,
                            empirical_p_two_sided=p_two, n_controls_ge_obs=int(np.sum(ctrl_diffs >= obs))))
mc = pd.DataFrame(mc_rows)
mc['bh_q_two_sided'] = bh(mc['empirical_p_two_sided'].values)
mc.to_csv(os.path.join(OUT, 'ind_niche_matched_controls_summary.csv'), index=False)
print('\nMatched-control niche summary:')
print(mc[mc['neighbor_type'].isin(['Fibroblast','Macrophage','Epithelial'])].round(3).to_string(index=False))

# 9) orthogonal SpotMap-based niche (does not depend on NNLS reference)
sm_rows = []
for feat in CANDS + ['MPscore']:
    high, low, rule = split_high_low(feat)
    nh, nl = int(high.sum()), int(low.sum())
    for lab_name, col in [('Fibroblast','spotmap_neigh_Fibroblast'), ('Macrophage','spotmap_neigh_Macrophage'),
                          ('Squamous','spotmap_neigh_Squamous'), ('Endothelial','spotmap_neigh_Endothelial')]:
        nf = spots[col].values.astype(float)
        obs = float(nf[high].mean() - nf[low].mean())
        perm = np.empty(nperm)
        for b in range(nperm):
            selp = rng.permutation(len(spots))
            perm[b] = nf[selp[:nh]].mean() - nf[selp[nh:nh + nl]].mean()
        p_perm = float((1 + np.sum(np.abs(perm) >= abs(obs))) / (nperm + 1))
        sm_rows.append(dict(candidate=feat, neighbor_label=lab_name, n_high=nh, n_low=nl,
                            mean_neigh_high=float(nf[high].mean()), mean_neigh_low=float(nf[low].mean()),
                            diff=obs, perm_p=p_perm))
smniche = pd.DataFrame(sm_rows)
smniche['bh_q_all'] = bh(smniche['perm_p'].values)
smniche.to_csv(os.path.join(OUT, 'ind_spotmap_niche.csv'), index=False)
print('\nOrthogonal SpotMap-based niche:')
print(smniche[smniche['neighbor_label'].isin(['Fibroblast','Macrophage','Squamous'])].round(3).to_string(index=False))

# 10) correlations candidate vs deconv compartments
cor_rows = []
for feat in CANDS + ['MPscore']:
    for t in TYPES9:
        rho, p = spearmanr(spots[feat + '_z'], spots['prop_' + t])
        cor_rows.append(dict(candidate=feat, compartment=t, spearman_rho=rho, p=p, n=len(spots)))
pd.DataFrame(cor_rows).to_csv(os.path.join(OUT, 'ind_spatial_candidate_compartment_correlations.csv'), index=False)

spots.to_csv(os.path.join(OUT, 'ind_spatial_spot_level.csv.gz'), index=False)
print('\nDONE independent spatial validation. spots:', len(spots))
print('mean prop key:', spots[['prop_Epithelial','prop_Fibroblast','prop_Macrophage','prop_Endothelial']].mean().round(3).to_dict())