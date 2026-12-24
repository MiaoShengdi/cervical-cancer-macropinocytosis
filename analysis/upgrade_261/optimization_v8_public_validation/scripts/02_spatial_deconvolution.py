# Spatial deconvolution with marker-gene constrained NNLS and kNN niche analysis
import os, gzip
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.optimize import nnls
from scipy.stats import spearmanr
from scipy.spatial import cKDTree

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
OUT = os.path.join(BASE, 'optimization_v8_public_validation', 'results', 'spatial_deconv')
os.makedirs(OUT, exist_ok=True)
V7 = os.path.join(BASE, 'optimization_v7_orthogonal')
RAW = os.path.join(V7, 'data', 'spatial', 'raw')
SPOTS = os.path.join(V7, 'data', 'spatial', 'spatial_spots.csv.gz')

# 1) combined pseudobulk reference
pb1 = pd.read_csv(os.path.join(OUT, 'pseudobulk_CSCC.csv.gz'), index_col='gene')
pb2 = pd.read_csv(os.path.join(OUT, 'pseudobulk_ADC_treat.csv.gz'), index_col='gene')
n1 = pd.read_csv(os.path.join(OUT, 'ncells_CSCC.csv')).set_index('cell_type')['n_cells']
n2 = pd.read_csv(os.path.join(OUT, 'ncells_ADC_treat.csv')).set_index('cell_type')['n_cells']
types = ['B/Plasma','Endothelial','Fibroblast','Macrophage','Mast','Neutrophil','SMC','T cell','Epithelial']
# combine Malignant and Normal epithelium into one Epithelial compartment for stable spatial mapping
for _pb, _n in [(pb1, n1), (pb2, n2)]:
    _wn = float(_n.get('Normal epithelium', 0)); _wm = float(_n.get('Malignant', 0))
    _pb['Epithelial'] = (_pb['Normal epithelium'] * _wn + _pb['Malignant'] * _wm) / max(_wn + _wm, 1.0)
genes = sorted(set(pb1.index) & set(pb2.index))
S = pd.DataFrame(index=genes, columns=types, dtype=float)
for t in types:
    a = pb1[t].reindex(genes) if t in pb1.columns else pd.Series(np.nan, index=genes)
    b = pb2[t].reindex(genes) if t in pb2.columns else pd.Series(np.nan, index=genes)
    wa = float(n1.get(t, 0)); wb = float(n2.get(t, 0))
    if t == 'Epithelial':
        wa = float(n1.get('Normal epithelium', 0) + n1.get('Malignant', 0))
        wb = float(n2.get('Normal epithelium', 0) + n2.get('Malignant', 0))
    if wa + wb == 0:
        S[t] = np.nan
    elif wa == 0:
        S[t] = b
    elif wb == 0:
        S[t] = a
    else:
        S[t] = (a * wa + b * wb) / (wa + wb)
S = S.dropna(how='any')
S = S[types]
print('reference genes x types:', S.shape)

mk = pd.concat([pd.read_csv(os.path.join(OUT, 'markers_CSCC.csv')),
                pd.read_csv(os.path.join(OUT, 'markers_ADC_treat.csv'))], ignore_index=True)
mk['cell_type'] = mk['cell_type'].replace({'Normal epithelium':'Epithelial','Malignant':'Epithelial'})
mk = mk[mk['cell_type'].isin(types)]
mk = mk.sort_values(['cell_type','avg_log2FC'], ascending=[True, False])
mk_top = mk.groupby('cell_type').head(120)
marker_genes = sorted(set(mk_top['gene']) & set(S.index))
print('marker genes:', len(marker_genes))
S = S.loc[marker_genes]

# 2) read spatial features and matrices
spot_meta = pd.read_csv(SPOTS)
spot_meta['key'] = spot_meta['prefix'] + '|' + spot_meta['barcode']
files = {
    'Normal': ('GSM6360689_N', os.path.join(RAW, 'GSM6360689_N')),
    'HSIL': ('GSM6360690_HSIL', os.path.join(RAW, 'GSM6360690_HSIL')),
    'CSCC': ('GSM6360691_SCC', os.path.join(RAW, 'GSM6360691_SCC')),
    'ADC': ('GSM6360692_ADC', os.path.join(RAW, 'GSM6360692_ADC')),
}
feat_path = files['Normal'][1] + '.features.tsv.gz'
feat = pd.read_csv(feat_path, sep='\t', header=None, names=['ensg','symbol','type'])
symbols = feat['symbol'].astype(str).tolist()
row_idx = {}
for i, g in enumerate(symbols):
    if g in S.index and g not in row_idx:
        row_idx[g] = i
sel_genes = [g for g in marker_genes if g in row_idx]
S = S.loc[sel_genes]
print('spatial-present marker genes:', len(sel_genes))
scale = S.max(axis=1).values.astype(float)
scale[scale < 1e-6] = 1.0
S_scaled = S.values / scale[:, None]

prop_frames = []
for stage, (prefix, stem) in files.items():
    with gzip.open(stem + '.matrix.mtx.gz', 'rb') as f:
        m = mmread(f).tocsc()
    bcs = pd.read_csv(stem + '.barcodes.tsv.gz', header=None, compression='gzip')[0].astype(str).tolist()
    idx = np.array([row_idx[g] for g in sel_genes])
    sub = m[idx, :].toarray().astype(float)
    lib = np.asarray(m.sum(axis=0)).ravel().astype(float)
    sub = np.log1p(sub / np.maximum(lib, 1.0) * 10000.0)
    props = np.zeros((sub.shape[1], len(types)), dtype=float)
    for j in range(sub.shape[1]):
        y = sub[:, j] / scale
        w, _ = nnls(S_scaled, y)
        s = w.sum()
        w = w / s if s > 1e-9 else np.ones(len(types)) / len(types)
        props[j, :] = w
    dfp = pd.DataFrame(props, columns=['prop_' + t for t in types])
    dfp['key'] = [prefix + '|' + b for b in bcs]
    dfp['stage'] = stage
    prop_frames.append(dfp)
    print(stage, 'spots:', len(bcs), 'mean top props:', {t: round(float(dfp['prop_' + t].mean()), 3) for t in ['Macrophage','Fibroblast','Epithelial']})
prop = pd.concat(prop_frames, ignore_index=True)
spot = spot_meta.merge(prop, on=['key','stage'], how='left')
print('missing prop cells:', int(spot[['prop_' + t for t in types]].isna().sum().sum()))
spot.to_csv(os.path.join(OUT, 'spatial_deconv_proportions.csv.gz'), index=False)
print('saved proportions:', spot.shape)

# 3) correlations
cand_cols = {'ITGB1':'ITGB1_z', 'ARPC1B':'ARPC1B_z', 'ACTR2':'ACTR2_z', 'MPscore':'MPscore_z'}
cor_rows = []
for stage in ['Normal','HSIL','CSCC','ADC']:
    d = spot[spot['stage'] == stage]
    for cand, col in cand_cols.items():
        for t in types:
            rho, p = spearmanr(d[col].values, d['prop_' + t].values, nan_policy='omit')
            cor_rows.append(dict(stage=stage, candidate=cand, compartment=t, spearman_rho=rho, p=p, n=len(d)))
cor = pd.DataFrame(cor_rows)
cor.to_csv(os.path.join(OUT, 'spatial_deconv_correlations.csv'), index=False)

sanity = []
for t, legacy in [('Epithelial','Epithelial'), ('Macrophage','Macrophage'),
                  ('Fibroblast','CAF'), ('T cell','T_cell')]:
    if legacy in spot.columns:
        for stage in ['Normal','HSIL','CSCC','ADC']:
            d = spot[spot['stage'] == stage]
            rho, p = spearmanr(d['prop_' + t], d[legacy], nan_policy='omit')
            sanity.append(dict(stage=stage, deconv_type=t, legacy_score=legacy, spearman_rho=rho, p=p))
pd.DataFrame(sanity).to_csv(os.path.join(OUT, 'spatial_deconv_vs_legacy_scores.csv'), index=False)

# 4) kNN niche analysis
k = 6
neigh_rows = []
enrich_rows = []
rng = np.random.default_rng(20261224)
for stage in ['Normal','HSIL','CSCC','ADC']:
    d = spot[spot['stage'] == stage].reset_index(drop=True)
    coords = d[['array_row','array_col']].values.astype(float)
    tree = cKDTree(coords)
    dist, inds = tree.query(coords, k=min(k + 1, len(d)))
    neigh = []
    for i in range(len(d)):
        idx = [j for j in inds[i] if j != i][:k]
        neigh.append(idx)
    P = d[['prop_' + t for t in types]].values.astype(float)
    for t in types:
        d['neigh_' + t] = [np.mean(P[idx, types.index(t)]) if len(idx) else np.nan for idx in neigh]
    for cand, col in cand_cols.items():
        vals = d[col].values.astype(float)
        q75 = np.nanpercentile(vals, 75)
        q25 = np.nanpercentile(vals, 25)
        if q75 <= 0:
            high = vals > 0
            low = vals <= 0
        else:
            high = vals >= q75
            low = vals <= q25
        if high.sum() < 5 or low.sum() < 5:
            continue
        for t in ['Macrophage','Fibroblast','Epithelial','Endothelial','T cell']:
            ncol = 'neigh_' + t
            obs_diff = float(np.nanmean(d.loc[high, ncol]) - np.nanmean(d.loc[low, ncol]))
            nperm = 500
            perm_diffs = np.empty(nperm)
            for b in range(nperm):
                lab = rng.permutation(vals)
                if q75 <= 0:
                    hi = lab > 0; lo = lab <= 0
                else:
                    hi = lab >= q75; lo = lab <= q25
                perm_diffs[b] = np.nanmean(d.loc[hi, ncol]) - np.nanmean(d.loc[lo, ncol])
            p_perm = float((1 + np.sum(np.abs(perm_diffs) >= abs(obs_diff))) / (nperm + 1))
            neigh_rows.append(dict(stage=stage, candidate=cand, neighbor_type=t, n_high=int(high.sum()), n_low=int(low.sum()),
                                   mean_neigh_high=float(np.nanmean(d.loc[high, ncol])),
                                   mean_neigh_low=float(np.nanmean(d.loc[low, ncol])),
                                   diff=obs_diff, perm_p=p_perm))
        for t in ['Macrophage','Fibroblast','Epithelial']:
            tvals = d['prop_' + t].values.astype(float)
            tq75 = np.nanpercentile(tvals, 75)
            thigh = (tvals > 0) if tq75 <= 0 else (tvals >= tq75)
            nfrac = np.array([np.mean([thigh[j] for j in idx]) if len(idx) else np.nan for idx in neigh])
            obs = float(np.nanmean(nfrac[high]) - np.nanmean(nfrac[~high]))
            nperm = 500
            perm = np.empty(nperm)
            for b in range(nperm):
                lab = rng.permutation(high)
                perm[b] = np.nanmean(nfrac[lab]) - np.nanmean(nfrac[~lab])
            p_perm = float((1 + np.sum(np.abs(perm) >= abs(obs))) / (nperm + 1))
            enrich_rows.append(dict(stage=stage, candidate=cand, target_compartment=t, n_high=int(high.sum()),
                                    neigh_target_high_frac_high=float(np.nanmean(nfrac[high])),
                                    neigh_target_high_frac_rest=float(np.nanmean(nfrac[~high])),
                                    diff=obs, perm_p=p_perm))
    if stage in ('CSCC','ADC'):
        d.to_csv(os.path.join(OUT, 'spatial_deconv_%s_spot_level.csv.gz' % stage), index=False)
pd.DataFrame(neigh_rows).to_csv(os.path.join(OUT, 'spatial_niche_neighborhood.csv'), index=False)
pd.DataFrame(enrich_rows).to_csv(os.path.join(OUT, 'spatial_niche_target_enrichment.csv'), index=False)
print('neighborhood rows:', len(neigh_rows), 'enrichment rows:', len(enrich_rows))
print('DONE')

