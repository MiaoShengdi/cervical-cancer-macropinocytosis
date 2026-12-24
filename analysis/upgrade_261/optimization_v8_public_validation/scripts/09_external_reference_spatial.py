# Build an independent external scRNA reference (GSE168652 + GSE171894) and re-run
# marker-constrained NNLS deconvolution + kNN niche analysis on GSE208654 spatial sections.
import os, gzip, glob, gc
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from scipy.optimize import nnls
from scipy.stats import spearmanr
from scipy.spatial import cKDTree

BASE = r'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
V7 = os.path.join(BASE, 'optimization_v7_orthogonal')
OUT = os.path.join(V8, 'results', 'spatial_external_ref')
os.makedirs(OUT, exist_ok=True)
RAW = os.path.join(V7, 'data', 'spatial', 'raw')
SPOTS = os.path.join(V7, 'data', 'spatial', 'spatial_spots.csv.gz')
TYPES = ['B/Plasma','Endothelial','Fibroblast','Macrophage','Mast','Neutrophil','SMC','T cell','Epithelial']

# spatial feature list as gene universe
feat0 = pd.read_csv(os.path.join(RAW, 'GSM6360689_N.features.tsv.gz'), sep='\t', header=None, names=['ensg','symbol','type'])
spatial_genes = set(feat0['symbol'].astype(str))
print('spatial gene universe:', len(spatial_genes))

# saved external cell labels
cells = pd.read_csv(os.path.join(V8, 'results', 'public_scRNA', 'public_scRNA_cells.csv.gz'))
cells = cells[cells['cell_type'].isin(TYPES)].copy()
print('external labelled cells by sample:\n', cells.groupby(['sample','cell_type']).size().unstack(fill_value=0).to_string())

def accumulate_sample(pb_sum, pb_det, ncell, sample, path_type, path):
    """Return lists of group sums / detection / ncell for one sample, genes in spatial_genes."""
    if path_type == '10x':
        feat = pd.read_csv(os.path.join(path, 'features.tsv.gz'), sep='\t', header=None, dtype=str)
        syms = feat[1].values if feat.shape[1] >= 2 else feat[0].values
        barcodes = pd.read_csv(os.path.join(path, 'barcodes.tsv.gz'), sep='\t', header=None, dtype=str)[0].values
        label_map = dict(zip(cells.loc[cells['sample']==sample, 'cell'], cells.loc[cells['sample']==sample, 'cell_type']))
        gidx = np.array([TYPES.index(label_map[b]) if b in label_map else len(TYPES) for b in barcodes], dtype=np.int32)
        # rows present in spatial universe (first symbol)
        rows = []
        genes = []
        seen = set()
        for i, g in enumerate(syms):
            if g in spatial_genes and g not in seen:
                seen.add(g); rows.append(i); genes.append(g)
        M = mmread(os.path.join(path, 'matrix.mtx.gz')).tocsc()
        lib = np.asarray(M.sum(axis=0)).ravel().astype(float)
        M = M.tocsr()[np.array(rows), :].tocsc()
        coo = M.tocoo()
        vals = np.log1p(coo.data.astype(float) / np.maximum(lib[coo.col], 1.0) * 10000.0)
        Y = sparse.csc_matrix((vals, (coo.row, coo.col)), shape=M.shape)
        G = sparse.csr_matrix((np.ones(M.shape[1], dtype=float), (np.arange(M.shape[1]), gidx)),
                              shape=(M.shape[1], len(TYPES) + 1))
        sums = (Y @ G).toarray()[:, :len(TYPES)]
        det = (sparse.csc_matrix((np.ones_like(M.data), M.indices, M.indptr), shape=M.shape) @ G).toarray()[:, :len(TYPES)]
        n = np.bincount(gidx, minlength=len(TYPES)+1)[:len(TYPES)]
        return genes, sums, det, n
    else:
        # BD Rhapsody text matrix: gene x cell values already normalised
        label_map = dict(zip(cells.loc[cells['sample']==sample, 'cell'], cells.loc[cells['sample']==sample, 'cell_type']))
        with gzip.open(path, 'rt', errors='replace') as f:
            for line in f:
                if line.startswith('#'): continue
                header = line.rstrip('\n').split('\t'); break
        gidx = np.array([TYPES.index(label_map[b]) if b in label_map else len(TYPES) for b in header], dtype=np.int32)
        n = np.bincount(gidx, minlength=len(TYPES)+1)[:len(TYPES)]
        genes = []; sum_rows = []; det_rows = []; seen = set()
        with gzip.open(path, 'rt', errors='replace') as f:
            for line in f:
                if line.startswith('#'): continue
                parts = line.rstrip('\n').split('\t')
                g = parts[0]
                if g not in spatial_genes or g in seen: continue
                seen.add(g)
                try:
                    vals = np.fromstring('\t'.join(parts[1:]), sep='\t')
                except Exception:
                    vals = np.array([float(x) if x not in ('','NA','nan') else 0.0 for x in parts[1:]], dtype=float)
                if len(vals) != len(header):
                    continue
                vals = np.nan_to_num(vals.astype(float), nan=0.0)
                genes.append(g)
                sum_rows.append(np.bincount(gidx, weights=vals, minlength=len(TYPES)+1)[:len(TYPES)])
                det_rows.append(np.bincount(gidx, weights=(vals > 0).astype(float), minlength=len(TYPES)+1)[:len(TYPES)])
        return genes, np.array(sum_rows), np.array(det_rows), n

# collect dataset-level pseudobulk profiles
datasets = []
root168 = os.path.join(V8, 'data', 'geo_scRNA', 'GSE168652')
for folder, sample in [('Tumor','GSE168652_Tumor'), ('Normal','GSE168652_Normal')]:
    print('parsing', sample)
    g, s, d, n = accumulate_sample(None, None, None, sample, '10x', os.path.join(root168, folder))
    datasets.append(dict(dataset='GSE168652', sample=sample, genes=g, sums=s, det=d, n=n))
    print('  genes', len(g), 'cells', n.sum())
    gc.collect()

root171 = os.path.join(V8, 'data', 'geo_scRNA', 'GSE171894')
for p in sorted(glob.glob(os.path.join(root171, '*.txt.gz'))):
    bn = os.path.basename(p)
    sample = 'GSE171894_' + bn.replace('GSM5236544_','').replace('GSM5236545_','').replace('GSM5236546_','').replace('GSM5236547_','').replace('.txt.gz','')
    print('parsing', sample)
    g, s, d, n = accumulate_sample(None, None, None, sample, 'bd', p)
    datasets.append(dict(dataset='GSE171894', sample=sample, genes=g, sums=s, det=d, n=n))
    print('  genes', len(g), 'cells', n.sum())

# Build combined external reference (genes x 9 compartments), equal weight per dataset with sufficient cells
def combined_profile(ds_list):
    # gather all genes present in all datasets
    common = set(ds_list[0]['genes'])
    for ds in ds_list[1:]:
        common &= set(ds['genes'])
    common = sorted(common)
    genes = common
    # gene index for each dataset
    prof_by_ds = {}
    for ds in ds_list:
        gi = {g:i for i,g in enumerate(ds['genes'])}
        rows = np.array([gi[g] for g in genes])
        s = ds['sums'][rows, :].astype(float)
        d = ds['det'][rows, :].astype(float)
        n = ds['n'].astype(float)
        avg = np.full_like(s, np.nan)
        pct = np.full_like(d, np.nan)
        for j in range(len(TYPES)):
            if n[j] >= 20:
                avg[:, j] = s[:, j] / n[j]
                pct[:, j] = d[:, j] / n[j]
        prof_by_ds[ds['sample']] = dict(avg=avg, pct=pct, n=n)
    # average across samples (sample-balanced, not cell-weighted)
    avgs = []; pcts = []
    for smp, pr in prof_by_ds.items():
        avgs.append(pr['avg']); pcts.append(pr['pct'])
    avgs = np.array(avgs); pcts = np.array(pcts)
    ref_avg = np.nanmean(avgs, axis=0)
    ref_pct = np.nanmean(pcts, axis=0)
    return genes, ref_avg, ref_pct, prof_by_ds

genes, ref_avg, ref_pct, prof_by_ds = combined_profile(datasets)
print('external combined reference:', len(genes), 'genes x', len(TYPES), 'compartments')
print('mean cells per compartment per sample:')
smp_names = [ds['sample'] for ds in datasets]
nc_df = pd.DataFrame({s: datasets[i]['n'] for i,s in enumerate(smp_names)}, index=TYPES)
print(nc_df.to_string())

# markers: top genes per compartment by mean difference and detection, from external data only
mk_rows = []
for j, t in enumerate(TYPES):
    m = ref_avg[:, j]
    p = ref_pct[:, j]
    rest = np.nanmean(np.delete(ref_avg, j, axis=1), axis=1)
    diff = m - rest
    score = diff * np.sqrt(np.clip(p, 0, 1))
    dfj = pd.DataFrame({'cell_type': t, 'gene': genes, 'mean_comp': m, 'mean_rest': rest, 'diff': diff,
                        'pct_comp': p, 'marker_score': score})
    dfj = dfj[(dfj['pct_comp'] >= 0.10) & (dfj['diff'] > 0)].sort_values('marker_score', ascending=False).head(100)
    mk_rows.append(dfj)
mk = pd.concat(mk_rows, ignore_index=True)
mk.to_csv(os.path.join(OUT, 'external_ref_markers.csv'), index=False)
marker_genes = sorted(set(mk['gene']))
print('external markers:', len(marker_genes), 'by type:\n', mk['cell_type'].value_counts().to_string())
print('top markers:\n', mk.groupby('cell_type').head(3)[['cell_type','gene','marker_score']].to_string(index=False))

# save external reference
ref_df = pd.DataFrame(ref_avg, index=genes, columns=TYPES)
ref_df.to_csv(os.path.join(OUT, 'external_ref_pseudobulk.csv.gz'), compression='gzip')
pct_df = pd.DataFrame(ref_pct, index=genes, columns=TYPES)
pct_df.to_csv(os.path.join(OUT, 'external_ref_pct_expressing.csv.gz'), compression='gzip')
nc_df.to_csv(os.path.join(OUT, 'external_ref_ncells.csv'))

# spatial NNLS with external reference
feat = feat0
symbols = feat['symbol'].astype(str).tolist()
row_idx = {}
for i, g in enumerate(symbols):
    if g in ref_df.index and g not in row_idx:
        row_idx[g] = i
sel_genes = [g for g in marker_genes if g in row_idx]
print('spatial-present external marker genes:', len(sel_genes))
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
    print('external-ref', stage, 'spots', len(bcs), {t: round(float(dfp['prop_'+t].mean()), 3) for t in ['Epithelial','Fibroblast','Macrophage']})
ext_prop = pd.concat(frames, ignore_index=True)
spot_meta = pd.read_csv(SPOTS)
spot_meta['key'] = spot_meta['prefix'] + '|' + spot_meta['barcode']
spot = spot_meta.merge(ext_prop, on=['key','stage'], how='left')
spot.to_csv(os.path.join(OUT, 'spatial_external_ref_proportions.csv.gz'), index=False)
print('saved external-ref proportions', spot.shape, 'missing', int(spot[['prop_'+t for t in TYPES]].isna().sum().sum()))

# mean fraction table
m = spot.groupby('stage')[['prop_' + t for t in TYPES]].mean()
m.to_csv(os.path.join(OUT, 'spatial_external_ref_mean_proportions.csv'))

# compare to primary same-cohort deconv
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

# kNN niche analyses on external-ref proportions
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

# compare niche effects primary vs external ref
ext_n = pd.DataFrame(neigh_rows)
pri_n = pd.read_csv(os.path.join(V8, 'results', 'spatial_deconv_four_stage', 'spatial_niche_neighborhood.csv'))
cmp = ext_n.merge(pri_n[['stage','candidate','neighbor_type','diff','perm_p']], on=['stage','candidate','neighbor_type'],
                  suffixes=('_external_ref','_primary'))
cmp['diff_change'] = cmp['diff_external_ref'] - cmp['diff_primary']
cmp.to_csv(os.path.join(OUT, 'spatial_niche_external_vs_primary.csv'), index=False)
print('\nNiche comparison (ITGB1/ARPC1B/MPscore; Fibro/Macro/Epi; primary P<=0.05):')
q = cmp[cmp.candidate.isin(['ITGB1','ARPC1B','MPscore']) & cmp.neighbor_type.isin(['Fibroblast','Macrophage','Epithelial'])]
print(q.round(3).to_string(index=False))
print('DONE external reference spatial')