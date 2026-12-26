# v42: extend the descriptive public scRNA-seq context from the focal three to all nine
# screen-positive genes (plus ACTR2), using exactly the same cells, annotation and preprocessing.
import os, gzip, glob
import numpy as np
import pandas as pd

BASE = r'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation'
ST = r'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/08_manuscript/v42_high_density/source_tables'
OUT = ST
os.makedirs(OUT, exist_ok=True)

MARKERS = {
 'Epithelial': ['EPCAM','KRT8','KRT18','KRT19','KRT5','KRT14','TP63','CDH1','KRT6A','KRT6B'],
 'Macrophage': ['CD68','CD163','CSF1R','C1QA','C1QB','LYZ','ITGAM','CD14','MSR1','APOE','TYROBP'],
 'Fibroblast': ['COL1A1','COL1A2','COL3A1','DCN','LUM','PDGFRB','FAP','POSTN','COL5A2'],
 'T cell': ['CD3D','CD3E','TRAC','CD2','CD8A','IL7R','NKG7','GZMK'],
 'B/Plasma': ['CD79A','MS4A1','MZB1','JCHAIN','IGHG1','IGKC'],
 'Endothelial': ['PECAM1','VWF','CDH5','CLDN5','EMCN'],
 'Neutrophil': ['FCGR3B','S100A8','S100A9','CSF3R'],
 'Mast': ['TPSAB1','CPA3','MS4A2','KIT'],
 'SMC': ['ACTA2','MYH11','TAGLN','CNN1'],
}
CANDIDATES = ['ITGB1','ARPC1B','ACTR2']
EXTRA = ['GSK3B','PIK3CA','SLC38A7','ARPC5','PARD6B','CTNNB1','DHODH']
ALL9 = ['GSK3B','ARPC1B','PIK3CA','ITGB1','SLC38A7','ARPC5','PARD6B','CTNNB1','DHODH','ACTR2']
# compact macropinocytosis-related panel for a module score
MP_PANEL = ['ITGB1','ITGAV','ITGB3','ITGB5','ITGA2','ITGA5','CD44','SDC1','SDC4','EGFR','MET','RAC1','CDC42','RHOA',
            'ARPC1A','ARPC1B','ARPC2','ARPC3','ARPC4','ARPC5','ACTR2','ACTR3','WASF2','ABI1','NCKAP1','CYFIP1','PTK2','SRC',
            'PIK3CA','PIK3CB','PIK3C3','RAB5A','RAB7A','RAB11A','RAB34','EHD2','CAV1','CAV2','CLTC','DNM2','OCRL','INPP5B',
            'APPL1','LGALS3','LAMP1','LAMP2','ATP6V1A','TFEB','HIF1A']
ALL_GENES = sorted(set(sum(MARKERS.values(), []) + CANDIDATES + EXTRA + MP_PANEL))


def score_and_annotate(expr, genes, sample, dataset):
    """expr: cells x genes log-normalised matrix (DataFrame); genes used for scoring."""
    n = expr.shape[0]
    z = pd.DataFrame(index=expr.index)
    for g in genes:
        x = expr[g].astype(float)
        s = x.std(ddof=0)
        z[g] = (x - x.mean()) / s if s > 0 else 0.0
    module = pd.DataFrame(index=expr.index)
    for ct, ms in MARKERS.items():
        ms2 = [m for m in ms if m in z.columns]
        module[ct] = z[ms2].mean(axis=1) if ms2 else -np.inf
    arr = module.values
    order = np.argsort(arr, axis=1)
    top = order[:, -1]
    second = order[:, -2]
    top_score = arr[np.arange(n), top]
    second_score = arr[np.arange(n), second]
    labels = np.array(list(module.columns))[top]
    margin = top_score - second_score
    labels = np.where((top_score > 0.25) & (margin > 0.10), labels, 'Unassigned')
    out = pd.DataFrame({'cell': expr.index, 'dataset': dataset, 'sample': sample, 'cell_type': labels,
                        'top_score': top_score, 'margin': margin}, index=expr.index)
    # candidate expression & MP score (focal three retain the exact v8 definition)
    for g in ALL9:
        out[g] = expr[g].values if g in expr.columns else np.nan
    mp_genes = [g for g in MP_PANEL if g in z.columns and g not in CANDIDATES]
    out['MPscore'] = z[mp_genes].mean(axis=1).values
    return out


def parse_10x(folder, sample, dataset):
    feat = pd.read_csv(os.path.join(folder, 'features.tsv.gz'), sep='\t', header=None, dtype=str)
    if feat.shape[1] >= 2:
        gene_symbol = feat[1].values
    else:
        gene_symbol = feat[0].values
    barcodes = pd.read_csv(os.path.join(folder, 'barcodes.tsv.gz'), sep='\t', header=None, dtype=str)[0].values
    g2i = {}
    for i, g in enumerate(gene_symbol):
        if g in ALL_GENES and g not in g2i:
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
            nrow, ncol, nnz = map(int, line.strip().split())
            break
        assert ncol == ncell, (ncol, ncell)
        chunks = pd.read_csv(f, sep=' ', header=None, names=['r','c','v'], chunksize=4_000_000,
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
    meta = pd.DataFrame({'total_UMI': total, 'n_genes': ngenes}, index=barcodes)
    keep = (meta['total_UMI'] >= 500) & (meta['n_genes'] >= 200)
    df = df.loc[keep]; meta = meta.loc[keep]
    # CP10K + log1p
    norm = np.log1p(df.div(meta['total_UMI'], axis=0) * 1e4)
    res = score_and_annotate(norm, sel_genes, sample, dataset)
    res['n_genes'] = meta['n_genes'].values
    res['total_UMI'] = meta['total_UMI'].values
    print(dataset, sample, 'kept', norm.shape[0], 'of', ncell, 'genes selected', len(sel_genes))
    return res


def parse_bd(path, sample, dataset, hpv):
    # file: metadata comment lines, then header row with cell barcodes, then gene x cell matrix
    rows = []; cells = None
    with gzip.open(path, 'rt', errors='replace') as f:
        for line in f:
            if line.startswith('#'):
                continue
            cells = line.rstrip('\n').split('\t')
            break
        for line in f:
            parts = line.rstrip('\n').split('\t')
            g = parts[0]
            if g in ALL_GENES:
                rows.append([float(x) if x not in ('', 'NA', 'nan') else np.nan for x in parts[1:]])
                # store gene separately
                rows[-1].append(g)
    genes = [r[-1] for r in rows]
    mat = np.array([r[:-1] for r in rows], dtype=np.float64).T  # cells x genes
    df = pd.DataFrame(mat, index=cells, columns=genes)
    keep = df.notna().any(axis=1) & (df.sum(axis=1) > 0)
    df = df.loc[keep].fillna(0.0)
    print(dataset, sample, 'cells', df.shape[0], 'genes selected', df.shape[1])
    res = score_and_annotate(df, list(df.columns), sample, dataset)
    res['hpv'] = hpv
    return res


if __name__ == '__main__':
    all_cells = []
    root168 = os.path.join(BASE, 'data', 'geo_scRNA', 'GSE168652')
    cells_t = parse_10x(os.path.join(root168, 'Tumor'), 'GSE168652_Tumor', 'GSE168652')
    cells_n = parse_10x(os.path.join(root168, 'Normal'), 'GSE168652_Normal', 'GSE168652')
    all_cells += [cells_t, cells_n]
    root171 = os.path.join(BASE, 'data', 'geo_scRNA', 'GSE171894')
    for p in sorted(glob.glob(os.path.join(root171, '*.txt.gz'))):
        bn = os.path.basename(p)
        hpv = 'HPV+' if 'HPV+' in bn else 'HPV-'
        sample = bn.replace('GSM5236544_', '').replace('GSM5236545_', '').replace('GSM5236546_', '').replace('GSM5236547_', '').replace('.txt.gz', '')
        all_cells.append(parse_bd(p, 'GSE171894_' + sample, 'GSE171894', hpv))
    cells = pd.concat(all_cells, ignore_index=True)

    # ---- GSE168652: descriptive tumour - normal differences by cell type (no cell-level P values) ----
    comp = []
    celltypes_168 = ['Epithelial','Macrophage','Fibroblast','T cell','Endothelial','SMC','B/Plasma','Neutrophil','Mast']
    for ct in celltypes_168:
        for g in ALL9:
            a = cells[(cells.dataset == 'GSE168652') & (cells['sample'] == 'GSE168652_Tumor') & (cells.cell_type == ct)][g].dropna()
            b = cells[(cells.dataset == 'GSE168652') & (cells['sample'] == 'GSE168652_Normal') & (cells.cell_type == ct)][g].dropna()
            if len(a) > 0 and len(b) > 0:
                comp.append({'dataset': 'GSE168652', 'gene': g, 'cell_type': ct,
                             'n_tumor': len(a), 'n_normal': len(b),
                             'mean_tumor': round(float(a.mean()), 4), 'mean_normal': round(float(b.mean()), 4),
                             'median_tumor': round(float(a.median()), 4), 'median_normal': round(float(b.median()), 4),
                             'pct_tumor': round(float((a > 0).mean()), 4), 'pct_normal': round(float((b > 0).mean()), 4),
                             'diff_mean': round(float(a.mean() - b.mean()), 4)})
    compdf = pd.DataFrame(comp)
    compdf.to_csv(os.path.join(OUT, 'v42_single_cell_gse168652_9genes_by_celltype.csv'), index=False)

    # ---- GSE171894: donor-level cell-type means, descriptive only ----
    d = cells[cells.dataset == 'GSE171894']
    g = d.groupby(['sample','hpv','cell_type'])[ALL9].mean().reset_index()
    g.to_csv(os.path.join(OUT, 'v42_single_cell_gse171894_donor_celltype_means.csv'), index=False)

    # ---- compact summary of key descriptive contrasts for the nine genes ----
    summary = []
    for gene in ALL9:
        s168 = compdf[(compdf.gene == gene) & (compdf.cell_type == 'Epithelial')]
        mac = compdf[(compdf.gene == gene) & (compdf.cell_type == 'Macrophage')]
        fib = compdf[(compdf.gene == gene) & (compdf.cell_type == 'Fibroblast')]
        epi = g[g.cell_type == 'Epithelial'][['sample', gene]].set_index('sample')[gene]
        macd = g[g.cell_type == 'Macrophage'][['sample', gene]].set_index('sample')[gene]
        # tumour cell-type mean range in GSE168652
        tumor_means = compdf[(compdf.gene == gene) & (compdf.n_tumor >= 20)].set_index('cell_type')['mean_tumor']
        summary.append({
            'gene': gene,
            'GSE168652_tumour_mean_range': ('%.3f-%.3f' % (tumor_means.min(), tumor_means.max())) if len(tumor_means) else 'NA',
            'GSE168652_epi_tumour_minus_normal': (round(float(s168['diff_mean'].iloc[0]), 4) if len(s168) else np.nan),
            'GSE168652_mac_tumour_minus_normal': (round(float(mac['diff_mean'].iloc[0]), 4) if len(mac) else np.nan),
            'GSE168652_fib_tumour_minus_normal': (round(float(fib['diff_mean'].iloc[0]), 4) if len(fib) else np.nan),
            'GSE171894_macrophage_mean_min': round(float(macd.min()), 4) if len(macd) else np.nan,
            'GSE171894_macrophage_mean_max': round(float(macd.max()), 4) if len(macd) else np.nan,
            'GSE171894_epithelial_mean_min': round(float(epi.min()), 4) if len(epi) else np.nan,
            'GSE171894_epithelial_mean_max': round(float(epi.max()), 4) if len(epi) else np.nan,
            'GSE171894_macrophage_gt_epithelial_donors': (int((macd.reindex(macd.index.intersection(epi.index)) > epi.reindex(macd.index.intersection(epi.index))).sum()) if len(macd.index.intersection(epi.index)) else np.nan),
        })
    summary = pd.DataFrame(summary)
    summary.to_csv(os.path.join(OUT, 'v42_single_cell_9genes_summary.csv'), index=False)
    print('\nNine-gene single-cell summary:')
    print(summary.round(3).to_string(index=False))
    print('DONE')