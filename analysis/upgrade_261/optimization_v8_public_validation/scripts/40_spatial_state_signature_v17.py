# -*- coding: utf-8 -*-
"""
v17: score C6_like / C7_like epithelial state signatures in GSE208654 four-stage
Visium spatial transcriptomics (Normal, HSIL, CSCC, ADC), test stage differences,
spot-level co-localisation with ARPC1B / ITGB1 / ACTR2, and adjust for myeloid /
fibroblast / epithelial composition and sequencing depth.
"""
import os, gzip, sys, time
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy import sparse
from scipy.stats import spearmanr, mannwhitneyu, kruskal, t as tdist

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v8_public_validation'
RAW = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v7_orthogonal\data\spatial\raw'
V15 = os.path.join(BASE, 'results', 'state_signature_validation')
V17 = os.path.join(BASE, 'results', 'spatial_state_validation')
os.makedirs(V17, exist_ok=True)

SECTIONS = [
    ('Normal', 'GSM6360689_N'),
    ('HSIL', 'GSM6360690_HSIL'),
    ('CSCC', 'GSM6360691_SCC'),
    ('ADC', 'GSM6360692_ADC'),
]

def log(msg):
    print(msg, flush=True)
    with open(os.path.join(V17, 'spatial_state_run.log'), 'a', encoding='utf-8') as fh:
        fh.write(msg + '\n')

# ---------- signature and genes ----------
sig = pd.read_csv(os.path.join(V15, 'state_signature_top_genes.csv'))
sig = sig[sig['valid'].astype(str).str.lower().isin(['true', '1'])].copy()
sig_genes = sig['gene'].astype(str).tolist()
sig_map = dict(zip(sig['gene'].astype(str), sig['signature'].astype(str)))
cands = ['ITGB1', 'ARPC1B', 'ACTR2']
sel_symbols = list(dict.fromkeys(sig_genes + cands))
log(f'signature genes: {len(sig_genes)}; selected symbols: {len(sel_symbols)}')

spot = pd.read_csv(os.path.join(BASE, 'results', 'spatial_deconv_four_stage', 'spatial_deconv_proportions.csv.gz'))
spot['key'] = spot['key'].astype(str)
log(f'spot table: {spot.shape}; stages: {spot["stage"].value_counts().to_dict()}')

frames = []
coverage = []
for stage, prefix in SECTIONS:
    t0 = time.time()
    fdir = RAW
    feat = pd.read_csv(os.path.join(fdir, prefix + '.features.tsv.gz'), sep='\t', header=None, names=['gene_id', 'symbol', 'type'])
    bc = pd.read_csv(os.path.join(fdir, prefix + '.barcodes.tsv.gz'), header=None, names=['barcode'])
    mtx = mmread(os.path.join(fdir, prefix + '.matrix.mtx.gz'))
    if not sparse.issparse(mtx):
        mtx = sparse.csc_matrix(mtx)
    mtx = mtx.tocsr()
    log(f'{prefix}: matrix {mtx.shape}, nnz {mtx.nnz}, load {time.time()-t0:.1f}s')
    assert mtx.shape[0] == feat.shape[0] and mtx.shape[1] == bc.shape[0]
    total = np.asarray(mtx.sum(axis=0)).ravel().astype(float)
    sym2idx = {}
    for i, s in enumerate(feat['symbol'].astype(str).tolist()):
        if s not in sym2idx:
            sym2idx[s] = i
    present = [g for g in sel_symbols if g in sym2idx]
    missing = [g for g in sel_symbols if g not in sym2idx]
    c6_present = [g for g in sig_genes if sig_map[g] == 'C6_like' and g in sym2idx]
    c7_present = [g for g in sig_genes if sig_map[g] == 'C7_like' and g in sym2idx]
    coverage.append({'stage': stage, 'prefix': prefix, 'n_spots_raw': mtx.shape[1],
                     'n_spots_qc': int((spot['prefix'] == prefix).sum()),
                     'c6_detected_in_features': len(c6_present), 'c7_detected_in_features': len(c7_present),
                     'candidates_detected': ','.join([g for g in cands if g in sym2idx]),
                     'missing_examples': ','.join(missing[:10])})
    idx = [sym2idx[g] for g in present]
    sub = mtx[idx, :].toarray().astype(float)  # genes x spots
    df = pd.DataFrame(sub.T, columns=present)
    df.insert(0, 'barcode', bc['barcode'].astype(str).values)
    df.insert(0, 'prefix', prefix)
    df.insert(0, 'stage', stage)
    df['key'] = prefix + '|' + df['barcode']
    df['nUMI_raw'] = total
    frames.append(df)
    log(f'{prefix}: selected {len(present)} genes; c6 {len(c6_present)} c7 {len(c7_present)}; {time.time()-t0:.1f}s')

raw = pd.concat(frames, ignore_index=True)
coverage_df = pd.DataFrame(coverage)
coverage_df.to_csv(os.path.join(V17, 'spatial_state_coverage.csv'), index=False)

# merge with QC spots and deconv / legacy scores
keep_cols = ['key', 'stage', 'prefix', 'barcode', 'array_row', 'array_col', 'nUMI', 'nGene',
             'MPscore_z', 'ITGB1_z', 'ARPC1B_z', 'ACTR2_z', 'Epithelial', 'Epithelial_raw',
             'Macrophage', 'Macrophage_raw', 'CAF', 'CAF_raw', 'T_cell', 'T_cell_raw',
             'prop_B/Plasma', 'prop_Endothelial', 'prop_Fibroblast', 'prop_Macrophage', 'prop_Mast',
             'prop_Neutrophil', 'prop_SMC', 'prop_T cell', 'prop_Epithelial']
keep_cols = [c for c in keep_cols if c in spot.columns]
meta = spot[keep_cols].copy()
meta = meta.drop(columns=['stage', 'prefix', 'barcode'])
dat = raw.merge(meta, on='key', how='inner')
log(f'merged QC spots: {dat.shape}; stages {dat["stage"].value_counts().to_dict()}')
assert dat['key'].is_unique

# total-UMI CP10K/log1p normalization from raw matrix
lib = dat['nUMI_raw'].astype(float).values
for g in sel_symbols:
    if g in dat.columns:
        dat[g + '_lognorm'] = np.log1p(dat[g].astype(float).values / np.maximum(lib, 1.0) * 1e4)
log(f'candidate expression vs legacy z (Pearson r): ' + ', '.join(
    [f'{g} {np.corrcoef(dat[g+"_lognorm"], dat[g+"_z"])[0,1]:.3f}' for g in cands if g in dat.columns]))

# global z across all four sections (for cross-stage comparison)
zcols = {}
for g in sig_genes:
    if g in dat.columns:
        x = dat[g + '_lognorm'].values.astype(float)
        mu, sd = np.nanmean(x), np.nanstd(x, ddof=1)
        zcols[g] = (x - mu) / sd if sd > 0 else x * 0.0
        dat[g + '_z'] = zcols[g]
c6_genes = [g for g in sig_genes if sig_map[g] == 'C6_like' and g in dat.columns]
c7_genes = [g for g in sig_genes if sig_map[g] == 'C7_like' and g in dat.columns]
dat['C6_score'] = np.mean(np.vstack([dat[g + '_z'].values for g in c6_genes]), axis=0)
dat['C7_score'] = np.mean(np.vstack([dat[g + '_z'].values for g in c7_genes]), axis=0)
dat['C7mC6_score'] = dat['C7_score'] - dat['C6_score']
dat['log_nUMI'] = np.log10(np.maximum(dat['nUMI_raw'].astype(float).values, 1.0))

# depth-residualized scores (linear regression on log10 total UMI)
for col in ['C6_score', 'C7_score', 'C7mC6_score']:
    x = dat['log_nUMI'].values
    y = dat[col].values
    b = np.polyfit(x, y, 1)
    dat[col + '_depthresid'] = y - np.polyval(b, x) + np.mean(y)

dat.to_csv(os.path.join(V17, 'spatial_state_scores_v17.csv.gz'), index=False)
log('saved spot-level scores: spatial_state_scores_v17.csv.gz')

# ---------- helpers ----------
def bh(p):
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return q
    pv = p[ok]
    order = np.argsort(pv)
    n = len(pv)
    qv = pv[order] * n / (np.arange(n) + 1)
    qv = np.minimum.accumulate(qv[::-1])[::-1]
    qv = np.clip(qv, 0, 1)
    out = np.empty(n)
    out[order] = qv
    q[ok] = out
    return q

def partial_spearman(x, y, covars):
    """Pearson correlation of residuals after regressing rank(x), rank(y) on covariates."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y) & np.all(np.isfinite(covars), axis=1)
    x = x[ok]; y = y[ok]; covars = covars[ok]
    if len(x) < 20:
        return np.nan, np.nan, int(len(x))
    rx = pd.Series(x).rank(method='average').values
    ry = pd.Series(y).rank(method='average').values
    X = np.column_stack([np.ones(len(x)), covars])
    bx, _, _, _ = np.linalg.lstsq(X, rx, rcond=None)
    by, _, _, _ = np.linalg.lstsq(X, ry, rcond=None)
    ex = rx - X @ bx
    ey = ry - X @ by
    r = np.corrcoef(ex, ey)[0, 1]
    df = len(x) - X.shape[1] - 1
    if df <= 0 or abs(r) >= 1:
        p = 0.0 if abs(r) >= 1 else np.nan
    else:
        tt = r * np.sqrt(df / (1 - r * r))
        p = 2 * tdist.sf(abs(tt), df)
    return r, p, int(len(x))

# ---------- stage summary + tests ----------
stage_order = ['Normal', 'HSIL', 'CSCC', 'ADC']
summary_rows = []
for st in stage_order:
    d = dat[dat['stage'] == st]
    for col in ['C6_score', 'C7_score', 'C7mC6_score', 'C6_score_depthresid', 'C7_score_depthresid', 'C7mC6_score_depthresid',
                'ARPC1B_lognorm', 'ITGB1_lognorm', 'ACTR2_lognorm', 'Macrophage', 'prop_Macrophage', 'CAF', 'prop_Fibroblast',
                'Epithelial', 'prop_Epithelial', 'T_cell', 'log_nUMI']:
        x = d[col].dropna().values
        summary_rows.append({'stage': st, 'metric': col, 'n': len(x), 'mean': float(np.mean(x)), 'sd': float(np.std(x, ddof=1)),
                             'median': float(np.median(x)), 'q1': float(np.percentile(x, 25)), 'q3': float(np.percentile(x, 75))})
summ = pd.DataFrame(summary_rows)
summ.to_csv(os.path.join(V17, 'spatial_state_stage_summary.csv'), index=False)

# stage tests: Kruskal-Wallis and pairwise Mann-Whitney (BH within metric)
test_rows = []
for col in ['C6_score', 'C7_score', 'C7mC6_score', 'C6_score_depthresid', 'C7_score_depthresid', 'C7mC6_score_depthresid',
            'ARPC1B_lognorm', 'ITGB1_lognorm', 'ACTR2_lognorm']:
    groups = [dat.loc[dat['stage'] == st, col].dropna().values for st in stage_order]
    try:
        H, pk = kruskal(*groups)
    except Exception:
        H, pk = np.nan, np.nan
    test_rows.append({'metric': col, 'contrast': 'Kruskal-Wallis(4 stages)', 'n1': len(dat), 'n2': np.nan,
                      'estimate': H, 'p': pk, 'note': 'rank test; descriptive one section per stage'})
    pairs = [('CSCC', 'ADC'), ('CSCC', 'Normal'), ('ADC', 'Normal'), ('HSIL', 'Normal'), ('CSCC', 'HSIL'), ('ADC', 'HSIL')]
    ps = []
    for a, b in pairs:
        xa = dat.loc[dat['stage'] == a, col].dropna().values
        xb = dat.loc[dat['stage'] == b, col].dropna().values
        try:
            U, p = mannwhitneyu(xa, xb, alternative='two-sided')
        except Exception:
            U, p = np.nan, np.nan
        ps.append(p)
        test_rows.append({'metric': col, 'contrast': f'{a} vs {b}', 'n1': len(xa), 'n2': len(xb),
                          'estimate': float(np.mean(xa) - np.mean(xb)), 'p': p,
                          'note': 'mean difference (a-b); spot-level descriptive'})
    qs = bh(ps)
    for i, q in enumerate(qs):
        # locate matching pairwise rows added in this metric block
        pass

tests = pd.DataFrame(test_rows)
# BH separately within each metric x family? apply across pairwise contrasts of each metric
qvals = []
for col in tests['metric'].unique():
    m = (tests['metric'] == col) & (tests['contrast'] != 'Kruskal-Wallis(4 stages)')
    idx = tests.index[m]
    tests.loc[idx, 'q'] = bh(tests.loc[idx, 'p'].values)
tests['q'] = tests['q'].fillna(tests['p'])
tests.to_csv(os.path.join(V17, 'spatial_state_stage_tests.csv'), index=False)

# ---------- correlations per stage ----------
corr_rows = []
for st in stage_order:
    d = dat[dat['stage'] == st]
    for sc in ['C6_score', 'C7_score', 'C7mC6_score']:
        for g in cands:
            x = d[sc].values; y = d[g + '_lognorm'].values
            r, p = spearmanr(x, y)
            corr_rows.append({'stage': st, 'score': sc, 'target': g, 'n': len(d), 'spearman_rho': r, 'p': p})
corr = pd.DataFrame(corr_rows)
corr['q'] = bh(corr['p'].values)
corr.to_csv(os.path.join(V17, 'spatial_state_candidate_correlations.csv'), index=False)

# correlations with TME scores / proportions
tme_rows = []
tme_targets = ['Macrophage', 'prop_Macrophage', 'Macrophage_raw', 'CAF', 'prop_Fibroblast', 'CAF_raw',
               'Epithelial', 'prop_Epithelial', 'T_cell', 'prop_T cell', 'MPscore_z', 'log_nUMI']
for st in stage_order:
    d = dat[dat['stage'] == st]
    for sc in ['C6_score', 'C7_score', 'C7mC6_score']:
        for tg in tme_targets:
            r, p = spearmanr(d[sc].values, d[tg].values)
            tme_rows.append({'stage': st, 'score': sc, 'target': tg, 'n': len(d), 'spearman_rho': r, 'p': p})
tme = pd.DataFrame(tme_rows)
tme['q'] = bh(tme['p'].values)
tme.to_csv(os.path.join(V17, 'spatial_state_tme_correlations.csv'), index=False)

# ---------- partial correlations ----------
part_rows = []
covsets = {
    'unadjusted': [],
    'adj_macrophage_marker_logUMI': ['Macrophage', 'log_nUMI'],
    'adj_TME_composition_logUMI': ['prop_Macrophage', 'prop_Fibroblast', 'prop_Epithelial', 'log_nUMI'],
    'adj_full_logUMI': ['Macrophage', 'prop_Macrophage', 'prop_Fibroblast', 'prop_Epithelial', 'log_nUMI'],
}
for st in stage_order:
    d = dat[dat['stage'] == st]
    for sc in ['C6_score', 'C7_score', 'C7mC6_score']:
        for g in cands:
            x = d[sc].values; y = d[g + '_lognorm'].values
            for cname, cv in covsets.items():
                if cname == 'unadjusted':
                    r, p = spearmanr(x, y); n = len(x)
                else:
                    r, p, n = partial_spearman(x, y, d[cv].values.astype(float))
                part_rows.append({'stage': st, 'score': sc, 'target': g, 'adjustment': cname, 'n': n,
                                  'rho': r, 'p': p})
part = pd.DataFrame(part_rows)
# BH within each adjustment x score x target across stages? easier within adjustment family per score-target
part['q'] = np.nan
for (sc, g, adj), grp in part.groupby(['score', 'target', 'adjustment']):
    part.loc[grp.index, 'q'] = bh(grp['p'].values)
part.to_csv(os.path.join(V17, 'spatial_state_partial_correlations.csv'), index=False)

# Also pooled across spots controlling stage? optional
pooled_rows = []
for sc in ['C6_score', 'C7_score', 'C7mC6_score']:
    for g in cands:
        r, p = spearmanr(dat[sc].values, dat[g + '_lognorm'].values)
        r2, p2, n2 = partial_spearman(dat[sc].values, dat[g + '_lognorm'].values,
                                      np.column_stack([pd.get_dummies(dat['stage'], drop_first=True).values.astype(float),
                                                       dat[['Macrophage', 'prop_Macrophage', 'prop_Fibroblast', 'prop_Epithelial', 'log_nUMI']].values.astype(float)]))
        pooled_rows.append({'score': sc, 'target': g, 'n': len(dat), 'spearman_rho': r, 'p': p,
                            'partial_rho_stage_TME_logUMI': r2, 'partial_p': p2})
pd.DataFrame(pooled_rows).to_csv(os.path.join(V17, 'spatial_state_pooled_correlations.csv'), index=False)

# ---------- high vs low quartile contrasts (within stage) ----------
q_rows = []
for st in stage_order:
    d = dat[dat['stage'] == st]
    for sc in ['C6_score', 'C7_score', 'C7mC6_score']:
        lo = d[d[sc] <= d[sc].quantile(0.25)]
        hi = d[d[sc] >= d[sc].quantile(0.75)]
        for tg in ['ARPC1B_lognorm', 'ITGB1_lognorm', 'ACTR2_lognorm', 'Macrophage', 'prop_Macrophage',
                   'CAF', 'prop_Fibroblast', 'Epithelial', 'prop_Epithelial', 'T_cell']:
            try:
                U, p = mannwhitneyu(hi[tg].values, lo[tg].values, alternative='two-sided')
            except Exception:
                p = np.nan
            q_rows.append({'stage': st, 'score': sc, 'target': tg, 'n_hi': len(hi), 'n_lo': len(lo),
                           'mean_hi': float(hi[tg].mean()), 'mean_lo': float(lo[tg].mean()),
                           'diff_hi_minus_lo': float(hi[tg].mean() - lo[tg].mean()), 'p': p})
qc = pd.DataFrame(q_rows)
qc['q'] = bh(qc['p'].values)
qc.to_csv(os.path.join(V17, 'spatial_state_quartile_contrasts.csv'), index=False)

log('DONE stage summary/tests/correlations/partial/quartile')
print(tests.to_string(index=False))
print('\nCandidate correlations (per stage):')
print(corr.to_string(index=False))
print('\nPartial C7-ARPC1B:')
print(part[(part['score'] == 'C7_score') & (part['target'] == 'ARPC1B')].to_string(index=False))
print('\nQuartile C7->ARPC1B / Macrophage:')
print(qc[(qc['score'] == 'C7_score') & (qc['target'].isin(['ARPC1B_lognorm', 'Macrophage', 'prop_Macrophage']))].to_string(index=False))