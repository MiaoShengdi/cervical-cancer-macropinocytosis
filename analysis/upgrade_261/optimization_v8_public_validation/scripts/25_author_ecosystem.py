# Author-annotated malignant states (C6_like vs C7_like) and CAF_MMP11 neighbourhood
# in the independent CSCC Stereo-seq section (Fan et al., DOI 10.57760/sciencedb.11624).
import os
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
V8 = os.path.join(BASE, 'optimization_v8_public_validation')
IND = os.path.join(V8, 'results', 'spatial_independent_validation')
FEATS = ['ITGB1_z', 'ARPC1B_z', 'ACTR2_z', 'MPscore_z']

spots = pd.read_csv(os.path.join(IND, 'ind_spatial_spot_level.csv.gz'))
ann = pd.read_csv(os.path.join(IND, 'ind_author_ecosystem_annotations.csv'))
extra = [c for c in ann.columns if c not in spots.columns and c != 'spot_id']
spots = spots.merge(ann[['spot_id'] + extra], on='spot_id', how='left')
print('merged shape', spots.shape, 'SpotType2 counts:', spots['SpotType2'].value_counts().to_dict())

def bh(p):
    p = np.asarray(p, float); n = len(p); order = np.argsort(p); q = np.empty(n); prev = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]; prev = min(prev, p[i] * n / (rank + 1)); q[i] = prev
    return np.clip(q, 0, 1)

# 1) group summary by author malignant state / normal
rows = []
for feat in FEATS + ['CAF_MMP11_neighborhood', 'CAF_MMP11', 'Community_Fibroblast', 'Community_Macro']:
    for grp in ['C6_like', 'C7_like', 'Normal']:
        v = spots.loc[spots['SpotType2'] == grp, feat].dropna()
        rows.append(dict(feature=feat, group=grp, n=len(v), mean=float(v.mean()), sd=float(v.std(ddof=1)),
                         sem=float(v.std(ddof=1) / np.sqrt(max(len(v), 1))), median=float(v.median())))
pd.DataFrame(rows).to_csv(os.path.join(IND, 'ind_author_state_summary.csv'), index=False)

# 2) pairwise Mann-Whitney tests (C6 vs C7 primary; all three pairs for transparency)
mw = []
for feat in FEATS + ['CAF_MMP11_neighborhood']:
    for g1, g2 in [('C6_like', 'C7_like'), ('C6_like', 'Normal'), ('C7_like', 'Normal')]:
        a = spots.loc[spots['SpotType2'] == g1, feat].dropna()
        b = spots.loc[spots['SpotType2'] == g2, feat].dropna()
        p = mannwhitneyu(a, b, alternative='two-sided').pvalue
        mw.append(dict(feature=feat, group1=g1, group2=g2, n1=len(a), n2=len(b),
                       mean1=float(a.mean()), mean2=float(b.mean()),
                       mean_diff=float(a.mean() - b.mean()), median_diff=float(a.median() - b.median()), p=p))
mw = pd.DataFrame(mw)
mw['bh_q'] = bh(mw['p'].values)
mw.to_csv(os.path.join(IND, 'ind_author_state_mw.csv'), index=False)
print('\nC6_like vs C7_like:')
print(mw[mw['group1'].eq('C6_like') & mw['group2'].eq('C7_like')].round(4).to_string(index=False))

# 3) CAF_MMP11 neighbourhood correlations
cor_rows = []
for scope, df in [('all_non_missing', spots.dropna(subset=['CAF_MMP11_neighborhood'])),
                  ('tumor_only', spots[spots['SpotType2'].isin(['C6_like', 'C7_like'])]),
                  ('C6_like', spots[spots['SpotType2'] == 'C6_like']),
                  ('C7_like', spots[spots['SpotType2'] == 'C7_like'])]:
    for feat in FEATS:
        d = df.dropna(subset=[feat, 'CAF_MMP11_neighborhood'])
        rho, p = spearmanr(d[feat], d['CAF_MMP11_neighborhood'])
        cor_rows.append(dict(scope=scope, feature=feat, n=len(d), spearman_rho=float(rho), p=float(p)))
    for feat in ['Community_Fibroblast', 'Community_Macro']:
        d = df.dropna(subset=[feat, 'CAF_MMP11_neighborhood'])
        rho, p = spearmanr(d['CAF_MMP11_neighborhood'], d[feat])
        cor_rows.append(dict(scope=scope, feature='CAF_vs_' + feat, n=len(d), spearman_rho=float(rho), p=float(p)))
cor = pd.DataFrame(cor_rows)
cor['bh_q'] = np.nan
for scope in cor['scope'].unique():
    mask = cor['scope'] == scope
    cor.loc[mask, 'bh_q'] = bh(cor.loc[mask, 'p'].values)
cor.to_csv(os.path.join(IND, 'ind_caf_neighborhood_correlations.csv'), index=False)
print('\nCAF_MMP11_neighbourhood correlations (tumor_only):')
print(cor[cor['scope'].eq('tumor_only')].round(4).to_string(index=False))

# 4) sensitivity: authors CAF_MMP11 value where defined (sparse; n=306 tumor spots)
sens = []
for feat in FEATS:
    d = spots.dropna(subset=[feat, 'CAF_MMP11'])
    rho, p = spearmanr(d[feat], d['CAF_MMP11'])
    sens.append(dict(feature=feat, n=len(d), spearman_rho=float(rho), p=float(p)))
pd.DataFrame(sens).to_csv(os.path.join(IND, 'ind_caf_mmp11_sparse_correlations.csv'), index=False)

spots.to_csv(os.path.join(IND, 'ind_spatial_spot_level.csv.gz'), index=False)
print('\nDONE author ecosystem analysis; rows', len(spots))
