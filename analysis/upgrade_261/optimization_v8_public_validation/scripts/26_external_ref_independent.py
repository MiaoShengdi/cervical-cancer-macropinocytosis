# Independent spatial section: external-only scRNA reference sensitivity analysis.
# The external reference (GSE168652 + GSE171894; filtered markers, 660 present) replaces
# the same-cohort nine-compartment reference for NNLS; candidate expression, total-UMI
# normalisation, high/low splits and matched-control genes are kept identical.
import os
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.optimize import nnls
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
IND = os.path.join(V8, 'results', 'spatial_independent_validation')
TYPES = ['B/Plasma', 'Endothelial', 'Fibroblast', 'Macrophage', 'Mast', 'Neutrophil', 'SMC', 'T cell', 'Epithelial']
CANDS = ['ITGB1', 'ARPC1B', 'ACTR2']
rng = np.random.default_rng(20261224)

spots = pd.read_csv(os.path.join(IND, 'ind_spatial_spot_level.csv.gz'))
n = len(spots)
lib = spots['nCount'].values.astype(float)

# selected matrix (candidates, MP genes, matched controls)
m = mmread(os.path.join(IND, 'ind_selected_counts.mtx')).tocsr()
genes_sel = [x.strip() for x in open(os.path.join(IND, 'ind_selected_genes.txt')) if x.strip()]
gidx = {g: i for i, g in enumerate(genes_sel)}
spot_ids = [x.strip() for x in open(os.path.join(IND, 'ind_selected_spots.txt')) if x.strip()]
assert spot_ids == list(spots['spot_id'].astype(str))
raw_sel = {}
def raw_row(g):
    if g not in raw_sel:
        raw_sel[g] = np.asarray(m[gidx[g], :].todense()).ravel().astype(float)
    return raw_sel[g]

# external marker counts (additional genes not in selected matrix)
em = mmread(os.path.join(IND, 'ind_external_marker_counts.mtx')).tocsr()
genes_em = [x.strip() for x in open(os.path.join(IND, 'ind_external_marker_genes.txt')) if x.strip()]
eidx = {g: i for i, g in enumerate(genes_em)}
raw_em = {}
def raw_row_ext(g):
    if g in gidx:
        return raw_row(g)
    if g not in raw_em:
        raw_em[g] = np.asarray(em[eidx[g], :].todense()).ravel().astype(float)
    return raw_em[g]

ref = pd.read_csv(os.path.join(V8, 'results', 'spatial_external_ref', 'external_ref_pseudobulk.csv.gz'), index_col=0)
markers_df = pd.read_csv(os.path.join(V8, 'results', 'spatial_external_ref_filtered', 'external_ref_filtered_markers.csv'))
marker_genes = sorted(set(markers_df['gene'].astype(str)))
present = [g for g in marker_genes if g in ref.index and (g in gidx or g in eidx)]
print('external filtered markers:', len(marker_genes), 'usable in independent object:', len(present))

# build normalized expression matrix for external markers using total UMI per spot
Xmark = np.zeros((n, len(present)), dtype=float)
for j, g in enumerate(present):
    raw = raw_row_ext(g)
    Xmark[:, j] = np.log1p(raw / np.maximum(lib, 1.0) * 10000.0)
S = ref.loc[present, TYPES].values.astype(float)
scale = S.max(axis=1); scale[scale < 1e-6] = 1.0
S_scaled = S / scale[:, None]
Y = Xmark / scale[None, :]
props = np.zeros((n, len(TYPES)), dtype=float)
for i in range(n):
    w, _ = nnls(S_scaled, Y[i])
    s = w.sum()
    props[i] = w / s if s > 1e-9 else np.ones(len(TYPES)) / len(TYPES)
for j, t in enumerate(TYPES):
    spots['ext_prop_' + t] = props[:, j]
print('external-ref mean proportions:', {t: round(float(props[:, j].mean()), 3) for j, t in enumerate(TYPES)})

# QC vs published SpotMap and agreement with primary same-cohort deconvolution
key_map = [('Epithelial', 'Squamous'), ('Fibroblast', 'Fibroblast'), ('Macrophage', 'Macro'),
           ('Endothelial', 'Endothelial'), ('T cell', 'CD4.T'), ('B/Plasma', 'B')]
qc = []
for comp, lab in key_map:
    ind = (spots['SpotMap'].astype(str) == lab).astype(float)
    rho, p = spearmanr(spots['ext_prop_' + comp], ind)
    qc.append(dict(compartment=comp, spotmap_label=lab, n_labeled=int(ind.sum()),
                   mean_prop_in_labeled=float(spots.loc[ind == 1, 'ext_prop_' + comp].mean()),
                   mean_prop_other=float(spots.loc[ind == 0, 'ext_prop_' + comp].mean()),
                   spearman_rho=float(rho), p=float(p)))
pd.DataFrame(qc).to_csv(os.path.join(IND, 'ind_external_ref_spotmap_qc.csv'), index=False)
print('\nExternal-ref QC vs SpotMap:')
print(pd.DataFrame(qc).round(3).to_string(index=False))

cmp_rows = []
for t in TYPES:
    rho, p = spearmanr(spots['ext_prop_' + t], spots['prop_' + t])
    cmp_rows.append(dict(compartment=t, spearman_rho_vs_primary=float(rho), p=float(p),
                         mean_primary=float(spots['prop_' + t].mean()),
                         mean_external=float(spots['ext_prop_' + t].mean())))
pd.DataFrame(cmp_rows).to_csv(os.path.join(IND, 'ind_external_vs_primary_deconv.csv'), index=False)
print('\nExternal vs primary deconv:')
print(pd.DataFrame(cmp_rows).round(3).to_string(index=False))

# kNN neighbourhood on the same coordinates
coords = spots[['x', 'y']].values.astype(float)
tree = cKDTree(coords)
k = 6
dist, inds = tree.query(coords, k=k + 1)
neigh = [[int(j) for j in inds[i] if int(j) != i][:k] for i in range(n)]
for t in ['Fibroblast', 'Macrophage', 'Epithelial']:
    arr = spots['ext_prop_' + t].values.astype(float)
    spots['ext_neigh_' + t] = [arr[idx].mean() if len(idx) else np.nan for idx in neigh]

# candidate high/low rules identical to primary analysis
def split_hl(feat):
    if feat == 'ITGB1':
        raw = raw_row('ITGB1')
        return raw > 0, raw <= 0
    z = spots[feat + '_z'].values.astype(float)
    q75, q25 = np.nanpercentile(z, 75), np.nanpercentile(z, 25)
    return z >= q75, z <= q25

def bh(p):
    p = np.asarray(p, float); n = len(p); order = np.argsort(p); q = np.empty(n); prev = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]; prev = min(prev, p[i] * n / (rank + 1)); q[i] = prev
    return np.clip(q, 0, 1)

nperm = 1000
targets = ['Fibroblast', 'Macrophage', 'Epithelial']
niche_rows = []
for feat in CANDS + ['MPscore']:
    high, low = split_hl(feat)
    nh, nl = int(high.sum()), int(low.sum())
    for t in targets:
        nf = spots['ext_neigh_' + t].values.astype(float)
        obs = float(nf[high].mean() - nf[low].mean())
        perm = np.empty(nperm)
        for b in range(nperm):
            sel = rng.permutation(n)
            perm[b] = nf[sel[:nh]].mean() - nf[sel[nh:nh + nl]].mean()
        p_perm = float((1 + np.sum(np.abs(perm) >= abs(obs))) / (nperm + 1))
        niche_rows.append(dict(candidate=feat, neighbor_type=t, n_high=nh, n_low=nl,
                               mean_neigh_high=float(nf[high].mean()), mean_neigh_low=float(nf[low].mean()),
                               diff=obs, perm_p=p_perm))
niche = pd.DataFrame(niche_rows)
niche['bh_q_all'] = bh(niche['perm_p'].values)
niche.to_csv(os.path.join(IND, 'ind_external_ref_niche_neighborhood.csv'), index=False)
print('\nExternal-ref niche:')
print(niche.round(3).to_string(index=False))

# matched-control negative controls under external reference
ctrls = pd.read_csv(os.path.join(IND, 'ind_matched_controls.csv'))
mc_rows = []
for feat in CANDS:
    high, low = split_hl(feat)
    sparse_rule = feat == 'ITGB1'
    for t in targets:
        nf = spots['ext_neigh_' + t].values.astype(float)
        obs = float(nf[high].mean() - nf[low].mean())
        ctrl_diffs = []
        for g in ctrls.loc[ctrls['candidate'] == feat, 'control_gene']:
            if g not in gidx:
                continue
            raw = raw_row(g)
            if sparse_rule:
                h = raw > 0; l = raw <= 0
            else:
                v = np.log1p(raw / np.maximum(lib, 1.0) * 10000.0)
                z = (v - v.mean()) / (v.std(ddof=0) + 1e-12)
                h = z >= np.percentile(z, 75); l = z <= np.percentile(z, 25)
            ctrl_diffs.append(float(nf[h].mean() - nf[l].mean()))
        ctrl_diffs = np.asarray(ctrl_diffs, dtype=float)
        mc_rows.append(dict(candidate=feat, neighbor_type=t, n_controls=len(ctrl_diffs),
                            observed_diff=obs, control_mean=float(ctrl_diffs.mean()),
                            control_q025=float(np.percentile(ctrl_diffs, 2.5)),
                            control_q975=float(np.percentile(ctrl_diffs, 97.5)),
                            empirical_p_greater=float((1 + np.sum(ctrl_diffs >= obs)) / (len(ctrl_diffs) + 1)),
                            empirical_p_less=float((1 + np.sum(ctrl_diffs <= obs)) / (len(ctrl_diffs) + 1)),
                            empirical_p_two_sided=float((1 + np.sum(np.abs(ctrl_diffs) >= abs(obs))) / (len(ctrl_diffs) + 1))))
mc = pd.DataFrame(mc_rows)
mc['bh_q_two_sided'] = bh(mc['empirical_p_two_sided'].values)
mc.to_csv(os.path.join(IND, 'ind_external_ref_niche_matched_controls.csv'), index=False)
print('\nExternal-ref matched controls:')
print(mc.round(3).to_string(index=False))

spots.to_csv(os.path.join(IND, 'ind_external_ref_spot_level.csv.gz'), index=False)
print('\nDONE external-reference sensitivity analysis')