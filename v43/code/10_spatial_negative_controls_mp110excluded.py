# Expression- and detection-matched negative-control genes for spatial neighbourhood enrichment.
# For each stage and candidate (ITGB1, ARPC1B), choose 50 non-marker genes with similar mean
# expression and detection rate, then compare the kNN neighbourhood difference with the observed value.
import os, gzip, sys
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.spatial import cKDTree

BASE = r'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
V7 = os.path.join(BASE, 'optimization_v7_orthogonal')
DEFAULT_PROP = os.path.join(V8, 'results', 'spatial_deconv_four_stage', 'spatial_deconv_proportions.csv.gz')
PROP_FILE = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_PROP
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(V8, 'results', 'spatial_negative_controls')
os.makedirs(OUT, exist_ok=True)
RAW = os.path.join(V7, 'data', 'spatial', 'raw')
PREV = os.path.join(V8, 'results', 'spatial_deconv')
TYPES = ['B/Plasma','Endothelial','Fibroblast','Macrophage','Mast','Neutrophil','SMC','T cell','Epithelial']
CAND = ['ITGB1','ARPC1B']

files = {
    'Normal': ('GSM6360689_N', os.path.join(RAW, 'GSM6360689_N')),
    'HSIL': ('GSM6360690_HSIL', os.path.join(RAW, 'GSM6360690_HSIL')),
    'CSCC': ('GSM6360691_SCC', os.path.join(RAW, 'GSM6360691_SCC')),
    'ADC': ('GSM6360692_ADC', os.path.join(RAW, 'GSM6360692_ADC')),
}
prop = pd.read_csv(PROP_FILE)
# marker genes to exclude from negative controls (compartment markers from the three reference datasets)
marker_union = set()
for fn in ['markers_CSCC.csv','markers_ADC_treat.csv','markers_HSIL_Treat.csv']:
    p = os.path.join(PREV, fn)
    if os.path.exists(p):
        d = pd.read_csv(p)
        marker_union |= set(d['gene'].astype(str))
print('marker genes excluded:', len(marker_union))

per_gene_rows = []
summary_rows = []
rng = np.random.default_rng(20261224)

for stage, (prefix, stem) in files.items():
    feat = pd.read_csv(stem + '.features.tsv.gz', sep='\t', header=None, names=['ensg','symbol','type'])
    bcs = pd.read_csv(stem + '.barcodes.tsv.gz', header=None, compression='gzip')[0].astype(str).tolist()
    with gzip.open(stem + '.matrix.mtx.gz', 'rb') as f:
        m = mmread(f).tocsc()
    lib = np.asarray(m.sum(axis=0)).ravel().astype(float)
    # gene-level mean and detection on log1p(CP10K)
    gene_sum = np.zeros(m.shape[0], dtype=float)
    gene_det = np.zeros(m.shape[0], dtype=float)
    # iterate CSC columns in chunks by converting to CSR for row sums of log-normalized data
    csr = m.tocsr()
    vals = np.log1p(csr.data.astype(float) / np.maximum(lib[csr.indices], 1.0) * 10000.0)
    # csr.indices here are column indices for each nonzero, and csr.indptr rows; need row per data
    row_per_data = np.repeat(np.arange(csr.shape[0]), np.diff(csr.indptr))
    gene_sum = np.bincount(row_per_data, weights=vals, minlength=csr.shape[0])
    gene_det = np.bincount(row_per_data, weights=(vals > 0).astype(float), minlength=csr.shape[0])
    mean_expr = gene_sum / max(m.shape[1], 1)
    pct_expr = gene_det / max(m.shape[1], 1)
    symbols = feat['symbol'].astype(str).values
    # first occurrence gene index
    g2i = {}
    for i, g in enumerate(symbols):
        if g not in g2i:
            g2i[g] = i
    # align spatial spot metadata
    d = prop[prop.stage == stage].copy()
    d['barcode'] = d['key'].str.split('|').str[1]
    # map barcodes: prop rows may be subset of bcs; align all bcs order
    bc_to_row = {b: i for i, b in enumerate(bcs)}
    keep_pos = [bc_to_row[b] for b in d['barcode'] if b in bc_to_row]
    d = d[d['barcode'].isin(bc_to_row)].reset_index(drop=True)
    order = [bc_to_row[b] for b in d['barcode']]
    coords = d[['array_row','array_col']].values.astype(float)
    tree = cKDTree(coords)
    _, inds = tree.query(coords, k=min(7, len(d)))
    neigh = [[j for j in inds[i] if j != i][:6] for i in range(len(d))]
    # target compartment-high neighbourhood fraction
    nfrac = {}
    for t in ['Fibroblast','Macrophage','Epithelial']:
        P = d['prop_' + t].values.astype(float)
        q75 = np.nanpercentile(P, 75)
        thigh = (P > 0) if q75 <= 0 else (P >= q75)
        nfrac[t] = np.array([np.mean([thigh[j] for j in idx]) if len(idx) else np.nan for idx in neigh])
    # candidate expression values in the same spot order
    X = csr[ :, order]  # genes x spots
    # helper for a gene's high/low difference
    def diff_for(gi, t):
        v = np.asarray(X[gi, :].todense()).ravel().astype(float)
        q75 = np.nanpercentile(v, 75); q25 = np.nanpercentile(v, 25)
        high = (v > 0) if q75 <= 0 else (v >= q75)
        low = (v <= 0) if q75 <= 0 else (v <= q25)
        if high.sum() < 5 or low.sum() < 5 or np.isnan(nfrac[t]).all():
            return np.nan, int(high.sum()), int(low.sum())
        return float(np.nanmean(nfrac[t][high]) - np.nanmean(nfrac[t][low])), int(high.sum()), int(low.sum())
    for cand in CAND:
        gi = g2i[cand]
        m_c = mean_expr[gi]; p_c = pct_expr[gi]
        # candidate matched controls: exclude candidate/markers/ribosomal/mito, require mean & detection positive
        mask = np.zeros(len(symbols), dtype=bool)
        mask[:] = True
        mp_genes = set(pd.read_csv(os.path.join(BASE, '08_manuscript', 'v35_high_density', 'Table_S4_MP110_gene_set.csv'))['Gene symbol'].astype(str))
        mask &= ~np.array([(g in marker_union) or (g in CAND) or (g in mp_genes) or g.startswith('MT-') or g.startswith('RP') for g in symbols])
        mask &= (mean_expr > 0.05) & (pct_expr > 0.05)
        # use first occurrence only
        idx_valid = []
        seen = set()
        for i in np.where(mask)[0]:
            g = symbols[i]
            if g in seen: continue
            seen.add(g); idx_valid.append(i)
        idx_valid = np.array(idx_valid, dtype=int)
        # exclude genes in g2i that are duplicate symbols not first; already first occurrence mostly
        dist = np.abs(mean_expr[idx_valid] - m_c) / (m_c + 0.1) + np.abs(pct_expr[idx_valid] - p_c) / (p_c + 0.1)
        sel = idx_valid[np.argsort(dist)[:50]]
        for t in ['Fibroblast','Macrophage','Epithelial']:
            obs, nh, nl = diff_for(gi, t)
            ctrl = []
            for gj in sel:
                dval, _, _ = diff_for(gj, t)
                if not np.isnan(dval):
                    ctrl.append(dval)
                    per_gene_rows.append(dict(stage=stage, candidate=cand, target=t, control_gene=symbols[gj],
                                              mean_expr=mean_expr[gj], pct_expr=pct_expr[gj], diff=dval))
            ctrl = np.array(ctrl)
            if np.isnan(obs) or len(ctrl) == 0: continue
            # one-sided empirical P for enrichment (positive) and depletion (negative)
            p_enrich = float((1 + np.sum(ctrl >= obs)) / (len(ctrl) + 1))
            p_deplete = float((1 + np.sum(ctrl <= obs)) / (len(ctrl) + 1))
            summary_rows.append(dict(stage=stage, candidate=cand, target=t, observed_diff=obs,
                                     n_control=len(ctrl), control_mean=float(np.mean(ctrl)),
                                     control_sd=float(np.std(ctrl, ddof=1)) if len(ctrl)>1 else np.nan,
                                     control_q025=float(np.percentile(ctrl, 2.5)), control_q975=float(np.percentile(ctrl, 97.5)),
                                     control_min=float(np.min(ctrl)), control_max=float(np.max(ctrl)),
                                     empirical_p_enrich=p_enrich, empirical_p_deplete=p_deplete,
                                     n_high=nh, n_low=nl, candidate_mean_expr=m_c, candidate_pct_expr=p_c))
    print('done', stage, 'spots', len(d))
pd.DataFrame(summary_rows).to_csv(os.path.join(OUT, 'spatial_negative_controls_summary.csv'), index=False)
pd.DataFrame(per_gene_rows).to_csv(os.path.join(OUT, 'spatial_negative_controls_per_gene.csv.gz'), index=False, compression='gzip')
print('\nSummary:')
s = pd.DataFrame(summary_rows)
print(s[s.target.isin(['Fibroblast','Macrophage'])].round(3).to_string(index=False))
print('DONE negative controls')