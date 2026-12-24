# Post-process saved public scRNA cell-level table (fix column access `sample` vs DataFrame.sample)
import os
import numpy as np
import pandas as pd
from scipy import stats

BASE = r'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation'
OUT = os.path.join(BASE, 'results', 'public_scRNA')
cells = pd.read_csv(os.path.join(OUT, 'public_scRNA_cells.csv.gz'))
CAND = ['ITGB1', 'ARPC1B', 'ACTR2']

# GSE168652 tumour vs adjacent normal, within cell types (single patient pair; cell-level p descriptive)
comp = []
for ct in sorted(cells['cell_type'].dropna().unique()):
    for g in CAND + ['MPscore']:
        a = cells[(cells['dataset'] == 'GSE168652') & (cells['sample'] == 'GSE168652_Tumor') & (cells['cell_type'] == ct)][g].dropna()
        b = cells[(cells['dataset'] == 'GSE168652') & (cells['sample'] == 'GSE168652_Normal') & (cells['cell_type'] == ct)][g].dropna()
        if len(a) >= 20 and len(b) >= 20:
            u, p = stats.mannwhitneyu(a, b, alternative='two-sided')
            comp.append(dict(cell_type=ct, feature=g, n_tumor=len(a), n_normal=len(b),
                             mean_tumor=a.mean(), mean_normal=b.mean(),
                             median_tumor=a.median(), median_normal=b.median(),
                             pct_tumor=(a > 0).mean(), pct_normal=(b > 0).mean(),
                             diff_mean=a.mean() - b.mean(), p_mannwhitney=p))
comp = pd.DataFrame(comp)
comp.to_csv(os.path.join(OUT, 'GSE168652_tumor_vs_normal_by_celltype.csv'), index=False)
print('GSE168652 comparisons:', comp.shape)
print(comp[comp.feature.isin(CAND)].sort_values(['feature','cell_type']).round(3).to_string(index=False))

# GSE171894 donor-level means (4 tumours; 2 HPV+, 2 HPV-)
d = cells[cells['dataset'] == 'GSE171894'].copy()
g = d.groupby(['sample','hpv','cell_type'])[CAND + ['MPscore']].agg(['mean','median'])
g.columns = ['_'.join(c) for c in g.columns]
g = g.reset_index()
g.to_csv(os.path.join(OUT, 'GSE171894_donor_celltype_means.csv'), index=False)
print('\nGSE171894 donor-level means (selected):')
print(g[g['cell_type'].isin(['Epithelial','Macrophage','Fibroblast'])][['sample','hpv','cell_type','ITGB1_mean','ARPC1B_mean','ACTR2_mean','MPscore_mean']].round(3).to_string(index=False))

# descriptive HPV+ vs HPV- donor-level summary (n=2/group; no inferential test)
h = d.groupby(['sample','hpv']).apply(lambda z: pd.Series({
    'n_cells': len(z),
    'pct_Epithelial': (z['cell_type']=='Epithelial').mean(),
    'ITGB1_mean_allcells': z['ITGB1'].mean(),
    'ARPC1B_mean_allcells': z['ARPC1B'].mean(),
    'ACTR2_mean_allcells': z['ACTR2'].mean(),
    'MPscore_mean_allcells': z['MPscore'].mean(),
})).reset_index()
h.to_csv(os.path.join(OUT, 'GSE171894_donor_summary.csv'), index=False)
print('\nGSE171894 donor summary:')
print(h.round(3).to_string(index=False))

# independence bookkeeping
ind = pd.DataFrame([
    dict(dataset='GSE168652', data_type='scRNA-seq (10x)', samples='1 CSCC tumour + 1 adjacent normal',
         donor_overlap_with_GSE208654='none (different GEO series/samples)', independent=True),
    dict(dataset='GSE171894', data_type='scRNA-seq (BD Rhapsody)', samples='4 CSCC tumours (2 HPV+, 2 HPV-)',
         donor_overlap_with_GSE208654='none (different GEO series/samples)', independent=True),
    dict(dataset='GSE208654', data_type='scRNA-seq + spatial (same study)', samples='GSE208654 scRNA (GSM6360680-85) + spatial (GSM6360689-92)',
         donor_overlap_with_GSE208654='same study; NOT independent', independent=False),
])
ind.to_csv(os.path.join(OUT, 'external_scRNA_independence_check.csv'), index=False)
print('\nDONE public scRNA summaries')