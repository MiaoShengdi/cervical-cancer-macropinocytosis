# Bulk compartment validation in TCGA-CESC using marker-gene signature scores
# (transparent MCP-counter-style marker score; CIBERSORTx/ESTIMATE were not available offline).
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = r'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261'
OUT = os.path.join(BASE, 'optimization_v8_public_validation', 'results', 'bulk_deconv')
TAB = os.path.join(OUT, 'tables'); os.makedirs(TAB, exist_ok=True)
DEC = os.path.join(BASE, 'optimization_v8_public_validation', 'results', 'spatial_deconv')
comps = ['B/Plasma','Endothelial','Fibroblast','Macrophage','Mast','Neutrophil','SMC','T cell','Epithelial']

# marker sets: top 40 by avg_log2FC per compartment in each subtype; union then top by mean rank
mk_all = []
for ds in ['CSCC','ADC_treat']:
    m = pd.read_csv(os.path.join(DEC, 'markers_%s.csv' % ds))
    m['compartment'] = m['cell_type'].replace({'Malignant':'Epithelial','Normal epithelium':'Epithelial'})
    m = m[m['compartment'].isin(comps)].copy()
    m['rank'] = m.groupby('compartment')['avg_log2FC'].rank(ascending=False, method='first')
    mk_all.append(m[['compartment','gene','rank']])
mk = pd.concat(mk_all).groupby(['compartment','gene'])['rank'].mean().reset_index()
marker_sets = {}
for c in comps:
    gs = mk[mk.compartment==c].sort_values('rank').head(50)['gene'].tolist()
    marker_sets[c] = gs

expr = pd.read_csv(os.path.join(BASE, 'optimization_v4', 'inputs', 'HiSeqV2.gz'), sep='\t', index_col=0)
expr = expr[~expr.index.duplicated(keep='first')]
samples = list(expr.columns)
print('TCGA expr', expr.shape)

def zrow(df):
    mu = df.mean(axis=1); sd = df.std(axis=1).replace(0, np.nan)
    return df.sub(mu, axis=0).div(sd, axis=0).fillna(0)

scores = pd.DataFrame(index=samples)
for c in comps:
    gs = [g for g in marker_sets[c] if g in expr.index]
    sub = expr.loc[gs]
    z = zrow(sub)
    scores[c] = z.mean(axis=0).values
    print(c, 'markers present', len(gs))
scores.index.name = 'sample'
scores.to_csv(os.path.join(TAB, 'TCGA_CESC_bulk_marker_scores.csv'))

# candidate expression and MPscore
cands = [g for g in ['ITGB1','ARPC1B','ACTR2'] if g in expr.index]
cdf = pd.DataFrame({g: zrow(expr.loc[[g]]).iloc[0].values for g in cands}, index=samples)
mpgenes = [g for g in ['ITGB1','ITGAV','ITGB3','ITGB5','ITGA2','ITGA5','CD44','SDC1','SDC4','EGFR','MET','RAC1','CDC42','RHOA',
 'ARPC1A','ARPC1B','ARPC2','ARPC3','ARPC4','ARPC5','ACTR2','ACTR3','WASF2','ABI1','NCKAP1','CYFIP1','PTK2','SRC',
 'PIK3CA','PIK3CB','PIK3C3','RAB5A','RAB7A','RAB11A','RAB34','EHD2','CAV1','CAV2','CLTC','DNM2','OCRL','INPP5B',
 'APPL1','LGALS3','LAMP1','LAMP2','ATP6V1A','TFEB','HIF1A'] if g in expr.index]
cdf['MPscore'] = zrow(expr.loc[mpgenes]).mean(axis=0).values

feat = pd.read_csv(os.path.join(BASE, 'optimization_v4', '01_tcga_multiomics', 'tables', 'table_sample_level_features.csv'))
feat['sample12'] = feat['sample12']
cdf['sample12'] = [s[:12] for s in cdf.index]
scores['sample12'] = [s[:12] for s in scores.index]
meta = feat[['sample12','histology','TME_Macrophage','TME_CAF','TME_Tcell','TME_Endothelial','TME_Cytotoxic']].drop_duplicates('sample12')
df = scores.reset_index().merge(cdf.reset_index().rename(columns={'index':'sample'}), on='sample12').merge(meta, on='sample12', how='left')
df.to_csv(os.path.join(TAB, 'TCGA_CESC_bulk_marker_scores_with_candidates.csv'), index=False)

def bh(p):
    p = np.asarray(p, float); n = len(p); order = np.argsort(p); q = np.empty(n); prev = 1.0
    for i in range(n-1, -1, -1):
        j = order[i]; prev = min(prev, p[j]*n/(i+1)); q[j] = prev
    return q

rows = []
for hist in ['SCC','ADC','All']:
    sub = df if hist == 'All' else df[df.histology == hist]
    for fg in cands + ['MPscore']:
        for comp in comps:
            r, p = spearmanr(sub[fg], sub[comp], nan_policy='omit')
            rows.append({'histology': hist, 'feature': fg, 'compartment': comp, 'n': len(sub), 'spearman_rho': r, 'p': p})
cor = pd.DataFrame(rows)
cor['fdr'] = bh(cor.p.fillna(1))
cor.to_csv(os.path.join(TAB, 'TCGA_CESC_bulk_marker_candidate_correlations.csv'), index=False)
print('\nSelected correlations:')
sel = cor[cor.feature.isin(['ITGB1','ARPC1B','ACTR2','MPscore']) & cor.compartment.isin(['Fibroblast','Macrophage','Epithelial','Endothelial','T cell'])]
print(sel.round(3).to_string(index=False))

srows = []
for comp, tme in [('Fibroblast','TME_CAF'),('Macrophage','TME_Macrophage'),('T cell','TME_Tcell'),('Endothelial','TME_Endothelial')]:
    r, p = spearmanr(df[comp], df[tme], nan_policy='omit')
    srows.append({'compartment': comp, 'legacy_score': tme, 'spearman_rho': r, 'p': p})
print('\nSanity vs legacy TME scores:')
print(pd.DataFrame(srows).round(3).to_string(index=False))
pd.DataFrame(srows).to_csv(os.path.join(TAB, 'TCGA_CESC_bulk_marker_vs_legacy_TME.csv'), index=False)
print('DONE')