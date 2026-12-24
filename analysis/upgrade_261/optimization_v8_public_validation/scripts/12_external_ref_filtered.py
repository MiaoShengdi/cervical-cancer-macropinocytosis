# Sensitivity analysis for external reference marker choice:
# rebuild external-only markers after excluding ribosomal protein (RPL/RPS) and
# mitochondrial (MT-) genes, then rerun marker-constrained NNLS and kNN niche analysis.
import os, gzip
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.optimize import nnls
from scipy.stats import spearmanr
from scipy.spatial import cKDTree

BASE = r'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
V7 = os.path.join(BASE, 'optimization_v7_orthogonal')
SRC = os.path.join(V8, 'results', 'spatial_external_ref')
OUT = os.path.join(V8, 'results', 'spatial_external_ref_filtered')
os.makedirs(OUT, exist_ok=True)
RAW = os.path.join(V7, 'data', 'spatial', 'raw')
SPOTS = os.path.join(V7, 'data', 'spatial', 'spatial_spots.csv.gz')
TYPES = ['B/Plasma','Endothelial','Fibroblast','Macrophage','Mast','Neutrophil','SMC','T cell','Epithelial']

ref_df = pd.read_csv(os.path.join(SRC, 'external_ref_pseudobulk.csv.gz'), index_col=0)
pct_df = pd.read_csv(os.path.join(SRC, 'external_ref_pct_expressing.csv.gz'), index_col=0)
genes = ref_df.index.astype(str).tolist()
ref_avg = ref_df.loc[:, TYPES].values.astype(float)
ref_pct = pct_df.loc[genes, TYPES].values.astype(float)

def is_ribo_mito(g):
    g = str(g).upper()
    return g.startswith('MT-') or g.startswith('RPL') or g.startswith('RPS') or g.startswith('MRPL') or g.startswith('MRPS')

keep = np.array([not is_ribo_mito(g) for g in genes])
print('genes excluded as ribosomal/mitochondrial:', int((~keep).sum()), 'of', len(genes))

mk_rows = []
for j, t in enumerate(TYPES):
    m = ref_avg[:, j].copy(); p = ref_pct[:, j].copy()
    rest = np.nanmean(np.delete(ref_avg, j, axis=1), axis=1)
    diff = m - rest
    score = diff * np.sqrt(np.clip(p, 0, 1))
    dfj = pd.DataFrame({'cell_type': t, 'gene': genes, 'mean_comp': m, 'mean_rest': rest,
                        'diff': diff, 'pct_comp': p, 'marker_score': score})
    dfj = dfj[keep & (dfj['pct_comp'] >= 0.10) & (dfj['diff'] > 0)].sort_values('marker_score', ascending=False).head(100)
    mk_rows.append(dfj)
mk = pd.concat(mk_rows, ignore_index=True)
mk.to_csv(os.path.join(OUT, 'external_ref_filtered_markers.csv'), index=False)
marker_genes = sorted(set(mk['gene']))
print('filtered external markers:', len(marker_genes), 'by type:\n', mk['cell_type'].value_counts().to_string())
print('top markers:\n', mk.groupby('cell_type').head(3)[['cell_type','gene','marker_score']].to_string(index=False))

feat0 = pd.read_csv(os.path.join(RAW, 'GSM6360689_N.features.tsv.gz'), sep='\t', header=None, names=['ensg','symbol','type'])
symbols = feat0['symbol'].astype(str).tolist()
row_idx = {}
for i, g in enumerate(symbols):
    if g in ref_df.index and g not in row_idx:
        row_idx[g] = i
sel_genes = [g for g in marker_genes if g in row_idx]
print('spatial-present filtered marker genes:', len(sel_genes))
S = ref_df.loc[sel_genes, TYPES]
scale = S.max(axis=1).values.astype(float); scale[scale < 1e-6] = 1.0
S_scaled = S.values / scale[:, None]
files = {
    'Normal': ('GSM6360689_N', os.path.join(RAW, 'GSM6360689_N')),
    'HSIL': ('GSM6360690_HSIL', os.path.join(RAW, 'GSM6360690_HSIL')),
    'CSCC': ('GSM6360691_SCC', os.path.join(RAW, 'GSM6360691_SCC')),
    'ADC': ('GSM6360692_ADC', os.path.join(RAW, 'GSM6360692_ADC')),
}
frames = []
for stage, (prefix, stem) in files.items():
    with gzip.open(stem + '.matrix.mtx.gz', 'rb') as f:
        m = mmread(f).tocsc()
    bcs = pd.read_csv(stem + '.barcodes.tsv.gz', header=None, compression='gzip')[0].astype(str).tolist()
    idx = np.array([row_idx[g] for g in sel_genes])
    sub = m[idx, :].toarray().astype(float)
    lib = np.asarray(m.sum(axis=0)).ravel().astype(float)
    sub = np.log1p(sub / np.maximum(lib, 1.0) * 10000.0)
    props = np.zeros((sub.shape[1], len(TYPES)), dtype=float)
    for j in range(sub.shape[1]):
        y = sub[:, j] / scale
        w, _ = nnls(S_scaled, y)
        s = w.sum()
        props[j, :] = w / s if s > 1e-9 else np.ones(len(TYPES)) / len(TYPES)
    dfp = pd.DataFrame(props, columns=['prop_' + t for t in TYPES])
    dfp['key'] = [prefix + '|' + b for b in bcs]; dfp['stage'] = stage
    frames.append(dfp)
    print('filtered external-ref', stage, 'spots', len(bcs), {t: round(float(dfp['prop_'+t].mean()), 3) for t in ['Epithelial','Fibroblast','Macrophage']})
ext_prop = pd.concat(frames, ignore_index=True)
spot_meta = pd.read_csv(SPOTS)
spot_meta['key'] = spot_meta['prefix'] + '|' + spot_meta['barcode']
spot = spot_meta.merge(ext_prop, on=['key','stage'], how='left')
spot.to_csv(os.path.join(OUT, 'spatial_external_ref_proportions.csv.gz'), index=False)
print('saved filtered external-ref proportions', spot.shape, 'missing', int(spot[['prop_'+t for t in TYPES]].isna().sum().sum()))

m = spot.groupby('stage')[['prop_' + t for t in TYPES]].mean()
m.to_csv(os.path.join(OUT, 'spatial_external_ref_mean_proportions.csv'))

primary = pd.read_csv(os.path.join(V8, 'results', 'spatial_deconv_four_stage', 'spatial_deconv_proportions.csv.gz'))
comp = []
for stage in ['Normal','HSIL','CSCC','ADC']:
    a = spot[spot.stage==stage].set_index('key'); b = primary[primary.stage==stage].set_index('key')
    common = a.index.intersection(b.index)
    for t in TYPES:
        rho, p = spearmanr(a.loc[common, 'prop_'+t], b.loc[common, 'prop_'+t], nan_policy='omit')
        comp.append(dict(stage=stage, compartment=t, spearman_rho=rho, p=p, n=len(common),
                         mean_primary=b.loc[common, 'prop_'+t].mean(), mean_external=a.loc[common, 'prop_'+t].mean()))
pd.DataFrame(comp).to_csv(os.path.join(OUT, 'spatial_external_vs_primary_deconv.csv'), index=False)

# kNN niche analyses
cand_cols = {'ITGB1':'ITGB1_z', 'ARPC1B':'ARPC1B_z', 'ACTR2':'ACTR2_z', 'MPscore':'MPscore_z'}
rng = np.random.default_rng(20261224)
neigh_rows = []
k = 6
for stage in ['Normal','HSIL','CSCC','ADC']:
    d = spot[spot.stage==stage].reset_index(drop=True)
    coords = d[['array_row','array_col']].values.astype(float)
    tree = cKDTree(coords)
    dist, inds = tree.query(coords, k=min(k+1, len(d)))
    neigh = [[j for j in inds[i] if j != i][:k] for i in range(len(d))]
    P = d[['prop_'+t for t in TYPES]].values.astype(float)
    for t in ['Fibroblast','Macrophage','Epithelial']:
        d['neigh_'+t] = [np.mean(P[idx, TYPES.index(t)]) if len(idx) else np.nan for idx in neigh]
    for cand, col in cand_cols.items():
        vals = d[col].values.astype(float)
        q75 = np.nanpercentile(vals, 75); q25 = np.nanpercentile(vals, 25)
        high = (vals > 0) if q75 <= 0 else (vals >= q75)
        low = (vals <= 0) if q75 <= 0 else (vals <= q25)
        if high.sum() < 5 or low.sum() < 5: continue
        for t in ['Fibroblast','Macrophage','Epithelial']:
            ncol = 'neigh_'+t
            obs = float(np.nanmean(d.loc[high, ncol]) - np.nanmean(d.loc[low, ncol]))
            nperm = 500
            perm = np.empty(nperm)
            for b in range(nperm):
                lab = rng.permutation(vals)
                hi = (lab > 0) if q75 <= 0 else (lab >= q75)
                lo = (lab <= 0) if q75 <= 0 else (lab <= q25)
                perm[b] = np.nanmean(d.loc[hi, ncol]) - np.nanmean(d.loc[lo, ncol])
            p_perm = float((1 + np.sum(np.abs(perm) >= abs(obs))) / (nperm + 1))
            neigh_rows.append(dict(stage=stage, candidate=cand, neighbor_type=t, n_high=int(high.sum()), n_low=int(low.sum()),
                                   mean_neigh_high=float(np.nanmean(d.loc[high, ncol])),
                                   mean_neigh_low=float(np.nanmean(d.loc[low, ncol])),
                                   diff=obs, perm_p=p_perm))
pd.DataFrame(neigh_rows).to_csv(os.path.join(OUT, 'spatial_external_ref_niche_neighborhood.csv'), index=False)

ext_n = pd.DataFrame(neigh_rows)
pri_n = pd.read_csv(os.path.join(V8, 'results', 'spatial_deconv_four_stage', 'spatial_niche_neighborhood.csv'))
full_n = pd.read_csv(os.path.join(SRC, 'spatial_external_ref_niche_neighborhood.csv'))
cmp = ext_n.merge(pri_n[['stage','candidate','neighbor_type','diff','perm_p']], on=['stage','candidate','neighbor_type'], suffixes=('_filtered_ref','_primary'))
cmp = cmp.merge(full_n[['stage','candidate','neighbor_type','diff']].rename(columns={'diff':'diff_full_external_ref'}), on=['stage','candidate','neighbor_type'], how='left')
cmp['diff_change'] = cmp['diff_filtered_ref'] - cmp['diff_primary']
cmp.to_csv(os.path.join(OUT, 'spatial_niche_filtered_vs_primary.csv'), index=False)
print('\nNiche comparison filtered external ref vs primary (ITGB1/ARPC1B/MPscore; key niches):')
q = cmp[cmp.candidate.isin(['ITGB1','ARPC1B','MPscore']) & cmp.neighbor_type.isin(['Fibroblast','Macrophage']) & cmp.stage.isin(['HSIL','CSCC','ADC'])]
print(q.round(3).to_string(index=False))
print('DONE filtered external reference spatial')