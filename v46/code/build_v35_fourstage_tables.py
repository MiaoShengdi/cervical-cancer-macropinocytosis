# v35 pipeline order: run this export first, then run build_v35_spatial_multiplicity.py (which adds within-24 and 51-test q columns to S11 and the 51-test q column to S17/S19).
# -*- coding: utf-8 -*-
# v34: export reselected four-stage matched-control tables (50 controls per stage-candidate,
# 110-gene macropinocytosis set excluded from the eligible pool) as S11 and S25 source CSVs.
import os, sys
import numpy as np
import pandas as pd

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
RES = sys.argv[1] if len(sys.argv) > 1 else os.path.join(BASE, r'optimization_v8_public_validation\results\spatial_negative_controls_mp110excluded')
V35 = os.path.join(BASE, r'08_manuscript\v35_high_density')
SRC = os.path.join(V35, 'source_tables')
os.makedirs(SRC, exist_ok=True)

s = pd.read_csv(os.path.join(RES, 'spatial_negative_controls_summary.csv'))
g = pd.read_csv(os.path.join(RES, 'spatial_negative_controls_per_gene.csv.gz'))
mp = pd.read_csv(os.path.join(BASE, r'08_manuscript\v35_high_density\Table_S4_MP110_gene_set.csv'))
mp_genes = set(mp['Gene symbol'].astype(str))

assert not (set(g.control_gene) & mp_genes), sorted(set(g.control_gene) & mp_genes)[:10]
assert s.n_control.eq(50).all()
assert len(s) == 24 and len(g) == 1200
assert g.drop_duplicates(['stage', 'candidate', 'control_gene']).shape[0] == 400

# S11: add direction_vs_control_range
dirs = []
for _, r in s.iterrows():
    if r.observed_diff > r.control_q975:
        dirs.append('above')
    elif r.observed_diff < r.control_q025:
        dirs.append('below')
    else:
        dirs.append('inside')
s['direction_vs_control_range'] = dirs
s.to_csv(os.path.join(SRC, 'GSE208654_spatial_negative_controls_summary.csv'), index=False)

# S25: per-gene reselected panels with selection distance
g = g.copy()
cand = s[['stage', 'candidate', 'candidate_mean_expr', 'candidate_pct_expr']].drop_duplicates()
g = g.merge(cand, on=['stage', 'candidate'], how='left', validate='many_to_one')
g['distance'] = (np.abs(g['mean_expr'] - g['candidate_mean_expr']) / (g['candidate_mean_expr'] + 0.1)
                 + np.abs(g['pct_expr'] - g['candidate_pct_expr']) / (g['candidate_pct_expr'] + 0.1))
g_out = g[['stage', 'candidate', 'target', 'control_gene', 'mean_expr', 'pct_expr', 'diff', 'distance']].copy()
g_out.to_csv(os.path.join(SRC, 'GSE208654_spatial_negative_controls_per_gene.csv'), index=False)

en = s.empirical_p_enrich < 0.05
de = s.empirical_p_deplete < 0.05
print('S11 shape', s.shape, 'n_control', sorted(s.n_control.unique().tolist()))
print('enrich nominal', int(en.sum()), 'deplete nominal', int(de.sum()), 'outside', int((en | de).sum()), 'inside', int((~(en | de)).sum()))
print('direction', s.direction_vs_control_range.value_counts().to_dict())
minp = min(s.empirical_p_enrich.min(), s.empirical_p_deplete.min())
print('min one-sided P', minp, 'Holm24', round(24 * minp, 6))
print('S25 shape', g_out.shape, 'unique controls', g_out.control_gene.nunique(), 'MP overlap', len(set(g_out.control_gene) & mp_genes))
print('distance by event max', g_out.distance.max(), 'min', g_out.distance.min())
print('outside rows:')
print(s.loc[en | de, ['stage', 'candidate', 'target', 'observed_diff', 'control_q025', 'control_q975', 'empirical_p_enrich', 'empirical_p_deplete', 'direction_vs_control_range']].round(4).to_string(index=False))