# -*- coding: utf-8 -*-
# v35: apply the same multiplicity logic to the four-stage matched-control panel:
# 1) 24-test BH family within GSE208654 (directional one-sided and equal-tailed two-sided P);
# 2) 51-test spatial matched-control sensitivity family (24 four-stage + 27 independent-section, equal-tailed two-sided P).
# Idempotent: reads v35 source tables if present, otherwise bootstraps from v34; recomputes all q columns from raw P.
import os, shutil
import numpy as np
import pandas as pd

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
V34 = os.path.join(BASE, '08_manuscript', 'v34_high_density')
V35 = os.path.join(BASE, '08_manuscript', 'v35_high_density')
for sub in ['source_tables', 'figures_main', 'code']:
    os.makedirs(os.path.join(V35, sub), exist_ok=True)

S11_NAME = 'GSE208654_spatial_negative_controls_summary.csv'
S17_NAME = 'ind_niche_matched_controls_summary.csv'
S19_NAME = 'ind_marker_module_matched_controls.csv'

# bootstrap only missing files from v34; never overwrite existing v35 outputs
for f in ['Table_S4_MP110_gene_set.csv', 'Table_S6_MPscore_genes.csv', 'Figure2_source_values.csv']:
    dst = os.path.join(V35, f)
    if not os.path.exists(dst):
        shutil.copy2(os.path.join(V34, f), dst)
for sub in ['figures_main', 'source_tables']:
    for f in os.listdir(os.path.join(V34, sub)):
        src = os.path.join(V34, sub, f)
        dst = os.path.join(V35, sub, f)
        if os.path.isfile(src) and not os.path.exists(dst):
            shutil.copy2(src, dst)


def bh(p):
    p = np.asarray(p, dtype=float)
    m = len(p)
    order = np.argsort(p, kind='mergesort')
    rank = np.empty(m, dtype=int)
    rank[order] = np.arange(1, m + 1)
    q = p * m / rank
    q = np.minimum.accumulate(q[order][::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(q, 1.0)
    return out


s11 = pd.read_csv(os.path.join(V35, 'source_tables', S11_NAME))
s17 = pd.read_csv(os.path.join(V35, 'source_tables', S17_NAME))
s19 = pd.read_csv(os.path.join(V35, 'source_tables', S19_NAME))
assert len(s11) == 24 and len(s17) == 15 and len(s19) == 12

# drop any v35-added columns so the script can be rerun idempotently
s11 = s11.drop(columns=[c for c in [
    'empirical_p_one_sided_directional', 'empirical_p_two_sided_equal_tailed',
    'bh_q_directional_within_24', 'bh_q_two_sided_within_24',
    'bh_q_two_sided_across_51_spatial_matched_controls'] if c in s11.columns])
s17 = s17.drop(columns=[c for c in ['bh_q_two_sided_across_51_spatial_matched_controls'] if c in s17.columns])
s19 = s19.drop(columns=[c for c in ['bh_q_two_sided_across_51_spatial_matched_controls'] if c in s19.columns])

# recompute the 27 independent-section family from its raw one-sided P values as an internal check
p27 = np.concatenate([
    np.minimum(1.0, 2.0 * np.minimum(s17['empirical_p_greater'].astype(float), s17['empirical_p_less'].astype(float))),
    np.minimum(1.0, 2.0 * np.minimum(s19['empirical_p_greater'].astype(float), s19['empirical_p_less'].astype(float))),
])
assert np.allclose(p27[:15], s17['empirical_p_two_sided'].astype(float), atol=1e-5)
assert np.allclose(p27[15:], s19['empirical_p_two_sided'].astype(float), atol=1e-5)
q27 = bh(p27)
if 'bh_q_across_27_matched_controls' in s17.columns:
    assert np.allclose(q27[:15], s17['bh_q_across_27_matched_controls'].astype(float), atol=1e-5)
if 'bh_q_across_27_matched_controls' in s19.columns:
    assert np.allclose(q27[15:], s19['bh_q_across_27_matched_controls'].astype(float), atol=1e-5)
s17['bh_q_across_27_matched_controls'] = q27[:15]
s19['bh_q_across_27_matched_controls'] = q27[15:]

# S11: add one-sided directional, equal-tailed two-sided, within-24 q (both scales)
s11['empirical_p_one_sided_directional'] = np.minimum(s11['empirical_p_enrich'].astype(float), s11['empirical_p_deplete'].astype(float))
s11['empirical_p_two_sided_equal_tailed'] = np.minimum(1.0, 2.0 * s11['empirical_p_one_sided_directional'])
s11['bh_q_directional_within_24'] = bh(s11['empirical_p_one_sided_directional'])
s11['bh_q_two_sided_within_24'] = bh(s11['empirical_p_two_sided_equal_tailed'])
new_cols = ['empirical_p_one_sided_directional', 'empirical_p_two_sided_equal_tailed',
            'bh_q_directional_within_24', 'bh_q_two_sided_within_24']
cols = [c for c in s11.columns if c not in new_cols]
insert_at = cols.index('empirical_p_deplete') + 1
cols[insert_at:insert_at] = new_cols
s11 = s11[cols]

# combined 51-test spatial matched-control sensitivity family (equal-tailed two-sided P)
p51 = np.concatenate([s11['empirical_p_two_sided_equal_tailed'].values, p27])
assert len(p51) == 51
q51 = bh(p51)
s11['bh_q_two_sided_across_51_spatial_matched_controls'] = q51[:24]
s17['bh_q_two_sided_across_51_spatial_matched_controls'] = q51[24:39]
s19['bh_q_two_sided_across_51_spatial_matched_controls'] = q51[39:]

s11.to_csv(os.path.join(V35, 'source_tables', S11_NAME), index=False)
s17.to_csv(os.path.join(V35, 'source_tables', S17_NAME), index=False)
s19.to_csv(os.path.join(V35, 'source_tables', S19_NAME), index=False)

print('S11 shape', s11.shape, 'cols', list(s11.columns))
print('S17 shape', s17.shape, 'last cols', list(s17.columns[-3:]))
print('S19 shape', s19.shape, 'last cols', list(s19.columns[-3:]))
print('S11 p_dir unique', sorted(set(np.round(s11['empirical_p_one_sided_directional'], 6))))
print('S11 p_two unique', sorted(set(np.round(s11['empirical_p_two_sided_equal_tailed'], 6))))
for c in ['bh_q_directional_within_24', 'bh_q_two_sided_within_24', 'bh_q_two_sided_across_51_spatial_matched_controls']:
    print(c, 'min', s11[c].min(), 'unique top', sorted(set(np.round(s11[c], 6)))[:5])
print('51 q unique', sorted(set(np.round(q51, 6))))
print('counts S11 p_dir<.05', int((s11['empirical_p_one_sided_directional'] < 0.05).sum()),
      'p_two<.05', int((s11['empirical_p_two_sided_equal_tailed'] < 0.05).sum()),
      'all51 p<.05', int((p51 < 0.05).sum()))
print('min q 24 dir', bh(s11['empirical_p_one_sided_directional']).min(), 'Holm24 dir', min(1, 24 * s11['empirical_p_one_sided_directional'].min()))
print('min q 24 two', bh(s11['empirical_p_two_sided_equal_tailed']).min(), 'Holm24 two', min(1, 24 * s11['empirical_p_two_sided_equal_tailed'].min()))
print('min q 51', q51.min(), 'Holm51', min(1, 51 * p51.min()))
print('27 q min S17', s17['bh_q_across_27_matched_controls'].min(), 'S19', s19['bh_q_across_27_matched_controls'].min())