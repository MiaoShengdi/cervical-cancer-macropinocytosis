# v35 pipeline order: run this export first, then run build_v35_spatial_multiplicity.py (which recomputes the 27-test family and adds the 51-test q column).
# -*- coding: utf-8 -*-
"""Recompute equal-tailed matched-control two-sided empirical P values and BH q values for the independent section.

The equal-tailed definition is min(1, 2 * min(P_greater, P_less)); superseded columns are retained as *_abs_zero_legacy for audit.
"""
import os
import numpy as np
import pandas as pd

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
IND = os.path.join(BASE, r'optimization_v8_public_validation\results\spatial_independent_validation')
SRC = os.path.join(BASE, r'08_manuscript\v35_high_density\source_tables')
os.makedirs(SRC, exist_ok=True)


def bh_q(pvals):
    m = len(pvals)
    order = np.argsort(pvals, kind='mergesort')
    q = np.empty(m, dtype=float)
    prev = 1.0
    for rank in range(m, 0, -1):
        idx = order[rank - 1]
        prev = min(prev, pvals[idx] * m / rank)
        q[idx] = prev
    return q


def correct(df, out_name):
    d = df.copy()
    p2 = np.minimum(1.0, 2.0 * np.minimum(d['empirical_p_greater'], d['empirical_p_less']))
    q2 = bh_q(p2.values)
    d['empirical_p_two_sided_abs_zero_legacy'] = d['empirical_p_two_sided']
    d['bh_q_two_sided_abs_zero_legacy'] = d['bh_q_two_sided']
    d['empirical_p_two_sided'] = np.round(p2, 6)
    d['bh_q_two_sided'] = np.round(q2, 6)
    d.to_csv(os.path.join(SRC, out_name), index=False)
    return d


for src_name in ['ind_niche_matched_controls_summary.csv', 'ind_marker_module_matched_controls.csv']:
    df = pd.read_csv(os.path.join(IND, src_name))
    out = correct(df, src_name)
    print(src_name, 'rows', len(out), 'min q', out['bh_q_two_sided'].min(),
          'nominal P<0.05', int((out['empirical_p_two_sided'] < 0.05).sum()))