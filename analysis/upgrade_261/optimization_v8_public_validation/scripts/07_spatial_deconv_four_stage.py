# Four-stage same-cohort spatial deconvolution (Normal, HSIL, CSCC, ADC)
# Reference: 4-stage scRNA pseudobulks (Control, HSIL Treat, CSCC, ADC Treat), marker-constrained NNLS
import os, gzip
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.optimize import nnls
from scipy.stats import spearmanr
from scipy.spatial import cKDTree

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
ROOT = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
PREV = os.path.join(V8, 'results', 'spatial_deconv')
OUT = os.path.join(V8, 'results', 'spatial_deconv_four_stage')
os.makedirs(OUT, exist_ok=True)
V7 = os.path.join(BASE, 'optimization_v7_orthogonal')
RAW = os.path.join(V7, 'data', 'spatial', 'raw')
SPOTS = os.path.join(V7, 'data', 'spatial', 'spatial_spots.csv.gz')

TYPES9 = ['B/Plasma','Endothelial','Fibroblast','Macrophage','Mast','Neutrophil','SMC','T cell','Epithelial']
TYPES10 = TYPES9 + ['HSIL']

def load_pb(fn):
    df = pd.read_csv(os.path.join(PREV, fn), index_col='gene')
    return df

pb_cscc = load_pb('pseudobulk_CSCC.csv.gz')
pb_adc = load_pb('pseudobulk_ADC_treat.csv.gz')
pb_ctrl = load_pb('pseudobulk_HSIL_Control.csv.gz')
pb_hsil = load_pb('pseudobulk_HSIL_Treat.csv.gz')
n_cscc = pd.read_csv(os.path.join(PREV, 'ncells_CSCC.csv')).set_index('cell_type')['n_cells']
n_adc = pd.read_csv(os.path.join(PREV, 'ncells_ADC_treat.csv')).set_index('cell_type')['n_cells']
n_ctrl = pd.read_csv(os.path.join(PREV, 'ncells_HSIL.csv')).query("Sample=='Control'").set_index('cellType')['n_cells']
n_hsil = pd.read_csv(os.path.join(PREV, 'ncells_HSIL.csv')).query("Sample=='HSIL'").set_index('cellType')['n_cells']

def merge_epi(pb, n, hsil_sep=False):
    pb = pb.copy()
    if 'Normal epithelium' in pb.columns or 'Malignant' in pb.columns:
        wn = float(n.get('Normal epithelium', 0)); wm = float(n.get('Malignant', 0))
        if wn + wm > 0:
            a = pb['Normal epithelium'] if 'Normal epithelium' in pb.columns else 0.0
            b = pb['Malignant'] if 'Malignant' in pb.columns else 0.0
            pb['Epithelial'] = (a * wn + b * wm) / (wn + wm)
    if 'HSIL' in pb.columns and not hsil_sep:
        we = float(n.get('epithelial cells', 0)); wh = float(n.get('HSIL', 0))
        if we + wh > 0:
            pb['Epithelial'] = (pb['Epithelial'] * we + pb['HSIL'] * wh) / (we + wh)
    pb['n_cells_total'] = sum(float(n.get(k, 0)) for k in n.index)
    return pb

# normalize columns for each stage
stages_pb = {
    'Normal': merge_epi(pb_ctrl, n_ctrl, hsil_sep=True),
    'HSIL': merge_epi(pb_hsil, n_hsil, hsil_sep=True),
    'CSCC': merge_epi(pb_cscc, n_cscc, hsil_sep=True),
    'ADC': merge_epi(pb_adc, n_adc, hsil_sep=True),
}
genes = sorted(set.intersection(*[set(pb.index) for pb in stages_pb.values()]))

def build_reference(types, stage_weights=None):
    if stage_weights is None:
        stage_weights = {s: 1.0 for s in stages_pb}
    S = pd.DataFrame(index=genes, columns=types, dtype=float)
    for t in types:
        vals = []
        for s, pb in stages_pb.items():
            if t in pb.columns and pb[t].notna().any() and float(pb[t].abs().sum()) > 0:
                vals.append(pb.loc[genes, t].astype(float))
        if len(vals) == 0:
            S[t] = np.nan
        else:
            S[t] = pd.concat(vals, axis=1).mean(axis=1)
    return S.dropna(how='any')

S9 = build_reference(TYPES9)
S10 = build_reference(TYPES10)
print('reference 9-comp:', S9.shape, '10-comp:', S10.shape)

# markers from the three datasets
mk_cscc = pd.read_csv(os.path.join(PREV, 'markers_CSCC.csv'))
mk_adc = pd.read_csv(os.path.join(PREV, 'markers_ADC_treat.csv'))
mk_hsil = pd.read_csv(os.path.join(PREV, 'markers_HSIL_Treat.csv'))
mk_hsil = mk_hsil.rename(columns={'cluster': 'raw_cluster'})
mk_hsil['cell_type'] = mk_hsil['broad']
mk = pd.concat([mk_cscc[['cell_type','gene','avg_log2FC']],
                mk_adc[['cell_type','gene','avg_log2FC']],
                mk_hsil[['cell_type','gene','avg_log2FC']]], ignore_index=True)
mk['cell_type'] = mk['cell_type'].replace({'Normal epithelium':'Epithelial','Malignant':'Epithelial'})
mk = mk[mk['cell_type'].isin(TYPES10)]
mk = mk.sort_values(['cell_type','avg_log2FC'], ascending=[True, False])
mk_top = mk.groupby(['cell_type','gene'], as_index=False)['avg_log2FC'].max()
mk_top = mk_top.sort_values(['cell_type','avg_log2FC'], ascending=[True, False]).groupby('cell_type').head(120)
marker_genes = sorted(set(mk_top['gene']) & set(S10.index))
print('marker genes (10 types):', len(marker_genes))

# spatial features
files = {
    'Normal': ('GSM6360689_N', os.path.join(RAW, 'GSM6360689_N')),
    'HSIL': ('GSM6360690_HSIL', os.path.join(RAW, 'GSM6360690_HSIL')),
    'CSCC': ('GSM6360691_SCC', os.path.join(RAW, 'GSM6360691_SCC')),
    'ADC': ('GSM6360692_ADC', os.path.join(RAW, 'GSM6360692_ADC')),
}
feat = pd.read_csv(files['Normal'][1] + '.features.tsv.gz', sep='\t', header=None, names=['ensg','symbol','type'])
symbols = feat['symbol'].astype(str).tolist()
row_idx = {}
for i, g in enumerate(symbols):
    if g in S10.index and g not in row_idx:
        row_idx[g] = i
sel_genes = [g for g in marker_genes if g in row_idx]
print('spatial-present marker genes:', len(sel_genes))

def run_nnls(S, types, tag):
    S = S.loc[sel_genes, types]
    scale = S.max(axis=1).values.astype(float)
    scale[scale < 1e-6] = 1.0
    S_scaled = S.values / scale[:, None]
    frames = []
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
        frames.append(dfp)
        print(tag, stage, 'spots:', len(bcs), {t: round(float(dfp['prop_'+t].mean()), 3) for t in ['Epithelial','HSIL','Macrophage','Fibroblast'] if 'prop_'+t in dfp})
    return pd.concat(frames, ignore_index=True)

prop9 = run_nnls(S9, TYPES9, '9-comp')
prop10 = run_nnls(S10, TYPES10, '10-comp')
spot_meta = pd.read_csv(SPOTS)
spot_meta['key'] = spot_meta['prefix'] + '|' + spot_meta['barcode']
spot = spot_meta.merge(prop9, on=['key','stage'], how='left')
spot.to_csv(os.path.join(OUT, 'spatial_deconv_proportions.csv.gz'), index=False)
prop10.to_csv(os.path.join(OUT, 'spatial_deconv_HSIL10c_proportions.csv.gz'), index=False)
print('saved 9-comp proportions:', spot.shape, 'missing', int(spot[['prop_'+t for t in TYPES9]].isna().sum().sum()))
print('10-comp mean prop_HSIL by stage:')
print(prop10.groupby('stage')['prop_HSIL'].mean().round(4).to_string())

# correlations candidate vs compartment
cand_cols = {'ITGB1':'ITGB1_z', 'ARPC1B':'ARPC1B_z', 'ACTR2':'ACTR2_z', 'MPscore':'MPscore_z'}
rows = []
for stage in ['Normal','HSIL','CSCC','ADC']:
    d = spot[spot['stage'] == stage]
    for cand, col in cand_cols.items():
        for t in TYPES9:
            rho, p = spearmanr(d[col].values, d['prop_' + t].values, nan_policy='omit')
            rows.append(dict(stage=stage, candidate=cand, compartment=t, spearman_rho=rho, p=p, n=len(d)))
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'spatial_deconv_correlations.csv'), index=False)

# legacy score sanity
sanity = []
for t, legacy in [('Epithelial','Epithelial'), ('Macrophage','Macrophage'), ('Fibroblast','CAF'), ('T cell','T_cell')]:
    if legacy in spot.columns:
        for stage in ['Normal','HSIL','CSCC','ADC']:
            d = spot[spot['stage'] == stage]
            rho, p = spearmanr(d['prop_' + t], d[legacy], nan_policy='omit')
            sanity.append(dict(stage=stage, deconv_type=t, legacy_score=legacy, spearman_rho=rho, p=p))
pd.DataFrame(sanity).to_csv(os.path.join(OUT, 'spatial_deconv_vs_legacy_scores.csv'), index=False)

# compare with previous 9-comp (no HSIL reference) for sections present
old = pd.read_csv(os.path.join(PREV, 'spatial_deconv_proportions.csv.gz'))
comp = []
for stage in ['Normal','HSIL','CSCC','ADC']:
    a = spot[spot['stage']==stage].set_index('key')
    b = old[old['stage']==stage].set_index('key')
    for t in TYPES9:
        ca, cb = 'prop_'+t, 'prop_'+t
        if ca in a.columns and cb in b.columns:
            common = a.index.intersection(b.index)
            rho, p = spearmanr(a.loc[common, ca], b.loc[common, cb], nan_policy='omit')
            comp.append(dict(stage=stage, compartment=t, rho_new_vs_old=rho, p=p, n=len(common),
                             mean_new=a.loc[common, ca].mean(), mean_old=b.loc[common, cb].mean()))
pd.DataFrame(comp).to_csv(os.path.join(OUT, 'spatial_deconv_vs_old_nohsil.csv'), index=False)

# kNN niche analysis on four-stage 9-comp proportions
k = 6
neigh_rows = []; enrich_rows = []
rng = np.random.default_rng(20261224)
for stage in ['Normal','HSIL','CSCC','ADC']:
    d = spot[spot['stage'] == stage].reset_index(drop=True)
    coords = d[['array_row','array_col']].values.astype(float)
    tree = cKDTree(coords)
    dist, inds = tree.query(coords, k=min(k + 1, len(d)))
    neigh = [[j for j in inds[i] if j != i][:k] for i in range(len(d))]
    P = d[['prop_' + t for t in TYPES9]].values.astype(float)
    for t in TYPES9:
        d['neigh_' + t] = [np.mean(P[idx, TYPES9.index(t)]) if len(idx) else np.nan for idx in neigh]
    for cand, col in cand_cols.items():
        vals = d[col].values.astype(float)
        q75 = np.nanpercentile(vals, 75); q25 = np.nanpercentile(vals, 25)
        if q75 <= 0:
            high = vals > 0; low = vals <= 0
        else:
            high = vals >= q75; low = vals <= q25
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
    if stage in ('CSCC','ADC','HSIL'):
        d.to_csv(os.path.join(OUT, 'spatial_deconv_%s_spot_level.csv.gz' % stage), index=False)
pd.DataFrame(neigh_rows).to_csv(os.path.join(OUT, 'spatial_niche_neighborhood.csv'), index=False)
pd.DataFrame(enrich_rows).to_csv(os.path.join(OUT, 'spatial_niche_target_enrichment.csv'), index=False)
print('neighborhood rows:', len(neigh_rows), 'enrichment rows:', len(enrich_rows))

# spatial_enrichment.csv candidate extraction (SpatialDE-style I / P from user-provided GSE208654 supplementary files)
name_map = {'HSILspatial':'HSIL','VISDS000673_spatial':'HSIL','正常spatial':'Normal','鳞癌spatial':'CSCC','腺癌spatial':'ADC'}
erows = []
for fold, stage in name_map.items():
    p = os.path.join(ROOT, fold, 'spatial_enrichment.csv')
    if not os.path.exists(p): continue
    d = pd.read_csv(p)
    d['Feature Name'] = d['Feature Name'].astype(str)
    for g in ['ITGB1','ARPC1B','ACTR2','MP_PANEL_MEAN_NOT_PRESENT']:
        q = d[d['Feature Name'] == g]
        if len(q):
            r = q.iloc[0]
            erows.append(dict(stage=stage, source_folder=fold, gene=g, I=float(r['I']), p_value=float(r['P value']),
                              adj_p=float(r['Adjusted p value']), median_norm_avg_counts=float(r.get('Median Normalized Average Counts', np.nan)),
                              barcodes_detected=float(r.get('Barcodes Detected per Feature', np.nan))))
# dedupe identical HSIL duplicates
er = pd.DataFrame(erows).drop_duplicates(subset=['stage','gene'])
er.to_csv(os.path.join(OUT, 'spatial_enrichment_candidates.csv'), index=False)
print(er.to_string(index=False))
print('DONE four-stage spatial')