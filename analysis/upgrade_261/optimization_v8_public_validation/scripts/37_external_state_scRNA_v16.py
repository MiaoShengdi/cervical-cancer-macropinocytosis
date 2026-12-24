# v16: external scRNA validation of C6_like/C7_like state signatures in tumor epithelial cells
# Datasets: GSE168652 (1 CSCC tumor + 1 adjacent normal, 10x) and GSE171894 (4 CSCC tumors, BD Rhapsody)
# Uses the same cell-type labels as script 04_public_scRNA_validation.py, but re-parses raw matrices
# for all signature genes, normalizes each cell by total UMI (CP10K, log1p), and scores signatures.
import os, gzip, glob
import numpy as np
import pandas as pd
from scipy import stats

BASE = r'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation'
STATE = os.path.join(BASE, 'results', 'state_signature_validation')
OUT = os.path.join(BASE, 'results', 'state_signature_validation')
os.makedirs(OUT, exist_ok=True)
sig = pd.read_csv(os.path.join(STATE, 'state_signature_top_genes.csv'))
g6 = sig.loc[sig.signature == 'C6_like', 'gene'].astype(str).tolist()
g7 = sig.loc[sig.signature == 'C7_like', 'gene'].astype(str).tolist()
CAND = ['ITGB1', 'ARPC1B', 'ACTR2']
EPI = ['EPCAM', 'KRT8', 'KRT18', 'KRT19', 'KRT5', 'KRT14', 'TP63', 'CDH1']
MAC = ['CD68', 'CD163', 'CSF1R', 'C1QA', 'C1QB', 'LYZ']
ALL = sorted(set(g6 + g7 + CAND + EPI + MAC))
print('requested signature genes:', len(g6), len(g7), 'total requested unique:', len(ALL))

labels = pd.read_csv(os.path.join(BASE, 'results', 'public_scRNA', 'public_scRNA_cells.csv.gz'),
                     dtype={'cell': str, 'sample': str})
labels = labels[labels.cell_type == 'Epithelial'].copy()
labels['key'] = labels['sample'].astype(str) + '||' + labels['cell'].astype(str)
print('epithelial label cells:', len(labels), labels.groupby('sample').size().to_dict())


def parse_10x(folder, sample):
    feat = pd.read_csv(os.path.join(folder, 'features.tsv.gz'), sep='\t', header=None, dtype=str)
    genes = feat[1].astype(str).values if feat.shape[1] >= 2 else feat[0].astype(str).values
    barcodes = pd.read_csv(os.path.join(folder, 'barcodes.tsv.gz'), sep='\t', header=None, dtype=str)[0].astype(str).values
    g2i = {}
    for i, g in enumerate(genes):
        if g in ALL and g not in g2i:
            g2i[g] = i
    sel_genes = sorted(g2i.keys())
    sel_rows = np.array([g2i[g] for g in sel_genes], dtype=np.int32)
    row_to_pos = pd.Series(np.arange(len(sel_genes)), index=sel_rows)
    ncell = len(barcodes)
    dense = np.zeros((len(sel_genes), ncell), dtype=np.int32)
    total = np.zeros(ncell, dtype=np.float64)
    ngenes = np.zeros(ncell, dtype=np.int32)
    with gzip.open(os.path.join(folder, 'matrix.mtx.gz'), 'rt') as f:
        for line in f:
            if line.startswith('%'):
                continue
            nrow, ncol, nnz = map(int, line.strip().split()); break
        assert ncol == ncell, (ncol, ncell)
        chunks = pd.read_csv(f, sep=' ', header=None, names=['r', 'c', 'v'], chunksize=4_000_000,
                             dtype={'r': np.int32, 'c': np.int32, 'v': np.int32})
        for ch in chunks:
            rr = ch['r'].values - 1; cc = ch['c'].values - 1; vv = ch['v'].values
            total += np.bincount(cc, weights=vv, minlength=ncell)
            ngenes += np.bincount(cc, minlength=ncell).astype(np.int32)
            m = np.isin(rr, sel_rows)
            if m.any():
                pos = row_to_pos.loc[rr[m]].values.astype(np.int32)
                dense[pos, cc[m]] += vv[m].astype(np.int32)
    df = pd.DataFrame(dense.T, index=barcodes, columns=sel_genes)
    print('10x', sample, 'cells', ncell, 'selected genes', len(sel_genes))
    return df, total, ngenes, sel_genes


def parse_bd(path, sample):
    with gzip.open(path, 'rt', errors='replace') as f:
        cells = None
        for line in f:
            if line.startswith('#'):
                continue
            cells = line.rstrip('\n').split('\t')
            break
        ncell = len(cells)
        total = np.zeros(ncell, dtype=np.float64)
        ngenes = np.zeros(ncell, dtype=np.int32)
        rows = []
        for line in f:
            parts = line.rstrip('\n').split('\t')
            g = parts[0]
            vals = parts[1:]
            if len(vals) != ncell:
                # guard against trailing tabs / malformed rows
                vals = (vals + [''] * ncell)[:ncell]
            try:
                arr = np.array([float(x) if x not in ('', 'NA', 'nan', 'NaN') else 0.0 for x in vals], dtype=np.float64)
            except Exception:
                continue
            total += arr
            ngenes += (arr > 0).astype(np.int32)
            if g in ALL:
                rows.append((g, arr))
    sel_genes = [g for g, _ in rows]
    mat = np.array([a for _, a in rows], dtype=np.float64) if rows else np.zeros((0, ncell))
    df = pd.DataFrame(mat.T, index=[str(x) for x in cells], columns=sel_genes)
    print('BD', sample, 'cells', ncell, 'selected genes', len(sel_genes))
    return df, total, ngenes, sel_genes


frames = []
coverage = []
# GSE168652
root168 = os.path.join(BASE, 'data', 'geo_scRNA', 'GSE168652')
for arm, folder in [('Tumor', os.path.join(root168, 'Tumor')), ('Normal', os.path.join(root168, 'Normal'))]:
    sample = 'GSE168652_' + arm
    df, total, ngenes, sel = parse_10x(folder, sample)
    df.index = [str(x) for x in df.index]
    # keep only labelled epithelial cells
    keep = df.index.isin(set(labels.loc[labels['sample'] == sample, 'cell']))
    df = df.loc[keep]; total = total[keep]; ngenes = ngenes[keep]
    print('  epithelial kept:', df.shape[0])
    frames.append((sample, 'GSE168652', arm, df, total, ngenes, sel))
    coverage.append({'dataset': 'GSE168652', 'sample': sample, 'selected_genes': len(sel),
                     'C6_genes': sum(g in set(sel) for g in g6), 'C7_genes': sum(g in set(sel) for g in g7)})

# GSE171894
root171 = os.path.join(BASE, 'data', 'geo_scRNA', 'GSE171894')
for p in sorted(glob.glob(os.path.join(root171, '*.txt.gz'))):
    bn = os.path.basename(p)
    sub = bn.split('_', 1)[1].replace('.txt.gz', '')
    sample = 'GSE171894_' + sub
    df, total, ngenes, sel = parse_bd(p, sample)
    keep = df.index.isin(set(labels.loc[labels['sample'] == sample, 'cell']))
    df = df.loc[keep]; total = total[keep]; ngenes = ngenes[keep]
    print('  epithelial kept:', df.shape[0])
    frames.append((sample, 'GSE171894', 'Tumor', df, total, ngenes, sel))
    coverage.append({'dataset': 'GSE171894', 'sample': sample, 'selected_genes': len(sel),
                     'C6_genes': sum(g in set(sel) for g in g6), 'C7_genes': sum(g in set(sel) for g in g7)})

cov = pd.DataFrame(coverage)
cov.to_csv(os.path.join(OUT, 'ext_state_signature_coverage.csv'), index=False)
print(cov.to_string(index=False))

# Build per-dataset normalized matrices and scores (z-score genes within dataset epithelial cells)
rows = []
for dataset in ['GSE168652', 'GSE171894']:
    sub = [x for x in frames if x[1] == dataset]
    all_cells = []
    gene_tables = []
    for (sample, ds, arm, df, total, ngenes, sel) in sub:
        meta = pd.DataFrame({'cell': df.index.astype(str), 'sample': sample, 'dataset': ds, 'arm': arm,
                             'total_UMI': total, 'n_genes': ngenes}, index=df.index)
        common = [g for g in ALL if g in df.columns]
        lognorm = np.log1p(df[common].div(np.maximum(total, 1), axis=0) * 1e4)
        gene_tables.append((meta, lognorm))
    genes = sorted(set().union(*[set(x[1].columns) for x in gene_tables]))
    # z-score each gene across all epithelial cells of this dataset
    big = pd.concat([x[1].reindex(columns=genes, fill_value=0.0) for x in gene_tables], axis=0)
    z = (big - big.mean(axis=0)) / big.std(axis=0, ddof=0).replace(0, np.nan)
    z = z.fillna(0.0)
    offset = 0
    for meta, lognorm in gene_tables:
        n = len(meta)
        idx = z.index[offset:offset + n]
        zz = z.iloc[offset:offset + n].copy()
        zz.index = meta['cell'].astype(str).values
        offset += n
        c6_use = [g for g in g6 if g in zz.columns]
        c7_use = [g for g in g7 if g in zz.columns]
        epi_use = [g for g in EPI if g in zz.columns]
        mac_use = [g for g in MAC if g in zz.columns]
        m = meta.copy()
        m.index = m['cell'].astype(str).values
        m['C6_score'] = zz[c6_use].mean(axis=1).values
        m['C7_score'] = zz[c7_use].mean(axis=1).values
        m['C7_minus_C6'] = m['C7_score'] - m['C6_score']
        for g in CAND:
            m[g] = lognorm[g].values if g in lognorm.columns else np.nan
        m['epi_score'] = zz[epi_use].mean(axis=1).values
        m['mac_score'] = zz[mac_use].mean(axis=1).values
        all_cells.append(m)
    cells = pd.concat(all_cells, ignore_index=True)
    cells['log_nUMI'] = np.log10(cells['total_UMI'].clip(lower=1))
    cells = cells[cells['total_UMI'] >= 500].copy()
    rows.append(cells)
    print(dataset, 'epithelial final:', len(cells), cells.groupby('sample').size().to_dict())
cells = pd.concat(rows, ignore_index=True)
cells.to_csv(os.path.join(OUT, 'ext_state_epithelial_cells.csv.gz'), index=False, compression='gzip')


def spearman(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 5:
        return np.nan, np.nan, int(ok.sum())
    rho, p = stats.spearmanr(x[ok], y[ok])
    return rho, p, int(ok.sum())


def partial_spearman(x, y, cov1, cov2):
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(cov1) & np.isfinite(cov2)
    if ok.sum() < 10:
        return np.nan, np.nan, int(ok.sum())
    # rank-transform then residualize on rank covariates
    rx = stats.rankdata(x[ok]); ry = stats.rankdata(y[ok])
    c1 = stats.rankdata(cov1[ok]); c2 = stats.rankdata(cov2[ok])
    X = np.column_stack([np.ones(ok.sum()), c1, c2])
    bx = np.linalg.lstsq(X, rx, rcond=None)[0]; by = np.linalg.lstsq(X, ry, rcond=None)[0]
    xr = rx - X @ bx; yr = ry - X @ by
    r = np.corrcoef(xr, yr)[0, 1]
    n = ok.sum(); df = n - 4
    t = r * np.sqrt(df / max(1e-12, 1 - r * r))
    p = 2 * stats.t.sf(abs(t), df)
    return r, p, int(n)

# summary by sample
summary_rows = []
for (dataset, sample), d in cells.groupby(['dataset', 'sample']):
    row = {'dataset': dataset, 'sample': sample, 'n_cells': len(d),
           'median_UMI': float(d['total_UMI'].median())}
    for col in ['C6_score', 'C7_score', 'C7_minus_C6', 'ARPC1B', 'ITGB1', 'ACTR2', 'epi_score', 'mac_score']:
        row[col + '_mean'] = float(d[col].mean()); row[col + '_median'] = float(d[col].median())
    summary_rows.append(row)
summary = pd.DataFrame(summary_rows)
summary.to_csv(os.path.join(OUT, 'ext_state_summary_by_sample.csv'), index=False)
print('\nSample summary:')
print(summary[['dataset', 'sample', 'n_cells', 'median_UMI', 'C6_score_mean', 'C7_score_mean',
               'C7_minus_C6_mean', 'ARPC1B_mean', 'ITGB1_mean']].round(4).to_string(index=False))

# GSE168652 tumor vs normal epithelial (descriptive)
tv_rows = []
d = cells[cells.dataset == 'GSE168652']
for feat in ['C6_score', 'C7_score', 'C7_minus_C6', 'ARPC1B', 'ITGB1', 'ACTR2']:
    a = d.loc[d.arm == 'Tumor', feat].dropna(); b = d.loc[d.arm == 'Normal', feat].dropna()
    u, p = stats.mannwhitneyu(a, b, alternative='two-sided')
    tv_rows.append({'feature': feat, 'n_tumor': len(a), 'n_normal': len(b),
                    'mean_tumor': a.mean(), 'mean_normal': b.mean(), 'diff_tumor_minus_normal': a.mean() - b.mean(),
                    'median_tumor': a.median(), 'median_normal': b.median(), 'p_mannwhitney': p})
tv = pd.DataFrame(tv_rows)
tv.to_csv(os.path.join(OUT, 'ext_state_gse168652_tumor_vs_normal.csv'), index=False)
print('\nGSE168652 tumor vs normal epithelial:')
print(tv.round(4).to_string(index=False))

# correlations per dataset (tumor epithelial only; GSE168652 normal shown separately as sensitivity)
cor_rows = []
for (dataset, sample, arm), d in cells.groupby(['dataset', 'sample', 'arm']):
    for score in ['C6_score', 'C7_score', 'C7_minus_C6']:
        for feat in CAND:
            rho, p, n = spearman(d[score].values, d[feat].values)
            prho, pp, pn = partial_spearman(d[score].values, d[feat].values, d['mac_score'].values, d['log_nUMI'].values)
            cor_rows.append({'dataset': dataset, 'sample': sample, 'arm': arm, 'score': score, 'feature': feat,
                             'n': n, 'spearman_rho': rho, 'p': p, 'partial_rho_ctrl_mac_nUMI': prho,
                             'partial_p': pp, 'partial_n': pn})
cor = pd.DataFrame(cor_rows)
cor.to_csv(os.path.join(OUT, 'ext_state_correlations_by_sample.csv'), index=False)
print('\nCorrelations (tumor samples):')
print(cor[cor.arm == 'Tumor'][['dataset', 'sample', 'score', 'feature', 'n', 'spearman_rho', 'p',
                               'partial_rho_ctrl_mac_nUMI', 'partial_p']].round(4).to_string(index=False))

# pooled tumor correlations and per-donor direction in GSE171894
pool_rows = []
for dataset in ['GSE168652', 'GSE171894']:
    d = cells[(cells.dataset == dataset) & (cells.arm == 'Tumor')]
    for score in ['C6_score', 'C7_score', 'C7_minus_C6']:
        for feat in CAND + ['mac_score', 'epi_score', 'log_nUMI']:
            rho, p, n = spearman(d[score].values, d[feat].values)
            prho, pp, pn = partial_spearman(d[score].values, d[feat].values, d['mac_score'].values, d['log_nUMI'].values) if feat in CAND else (np.nan, np.nan, np.nan)
            pool_rows.append({'dataset': dataset, 'score': score, 'feature': feat, 'n': n,
                              'spearman_rho': rho, 'p': p, 'partial_rho_ctrl_mac_nUMI': prho, 'partial_p': pp})
pool = pd.DataFrame(pool_rows)
pool.to_csv(os.path.join(OUT, 'ext_state_correlations_pooled_tumor.csv'), index=False)
print('\nPooled tumor correlations:')
print(pool[pool.feature.isin(['ARPC1B', 'ITGB1', 'ACTR2', 'mac_score', 'log_nUMI'])].round(4).to_string(index=False))

# GSE171894 donor-level counts of direction (4 donors)
donor_rows = []
d171 = cells[(cells.dataset == 'GSE171894') & (cells.arm == 'Tumor')]
for (sample,), dd in d171.groupby(['sample']):
    for score in ['C6_score', 'C7_score', 'C7_minus_C6']:
        for feat in CAND:
            rho, p, n = spearman(dd[score].values, dd[feat].values)
            donor_rows.append({'sample': sample, 'score': score, 'feature': feat, 'n': n,
                               'spearman_rho': rho, 'p': p})
donor = pd.DataFrame(donor_rows)
donor.to_csv(os.path.join(OUT, 'ext_state_correlations_gse171894_by_donor.csv'), index=False)
print('\nGSE171894 donor-level C7_minus_C6 correlations:')
print(donor[donor.score == 'C7_minus_C6'].round(3).to_string(index=False))

# Tertile contrast: C7-dominant (top third of C7-C6) vs C6-dominant (bottom third)
ter_rows = []
for (dataset, sample, arm), d in cells.groupby(['dataset', 'sample', 'arm']):
    d = d.dropna(subset=['C7_minus_C6'])
    if len(d) < 30:
        continue
    q1, q2 = d['C7_minus_C6'].quantile([1/3, 2/3])
    hi = d[d['C7_minus_C6'] >= q2]; lo = d[d['C7_minus_C6'] <= q1]
    for feat in ['ARPC1B', 'ITGB1', 'ACTR2']:
        a = hi[feat].dropna(); b = lo[feat].dropna()
        if len(a) < 5 or len(b) < 5:
            continue
        u, p = stats.mannwhitneyu(a, b, alternative='two-sided')
        ter_rows.append({'dataset': dataset, 'sample': sample, 'arm': arm, 'n_C7_dominant': len(a), 'n_C6_dominant': len(b),
                         'feature': feat, 'mean_C7_dominant': a.mean(), 'mean_C6_dominant': b.mean(),
                         'diff_C7_minus_C6_dominant': a.mean() - b.mean(), 'p_mannwhitney': p})
ter = pd.DataFrame(ter_rows)
ter.to_csv(os.path.join(OUT, 'ext_state_tertile_contrast.csv'), index=False)
print('\nTertile contrast (C7-dominant vs C6-dominant):')
print(ter.round(4).to_string(index=False))
print('\nDONE external scRNA state-signature validation')