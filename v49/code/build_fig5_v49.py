# -*- coding: utf-8 -*-
"""Figure 5 (v49) — restyled to the journal-wide visual system used by
Figures 1-4 and 7: fixed 7.2-in width, shared typography/spine weights,
fixed-column panel letters and the shared blue/orange/teal/purple palette.
All data, estimates, intervals and panel meanings are unchanged from v47.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 7.0,
    'axes.labelsize': 7.0, 'xtick.labelsize': 6.2, 'ytick.labelsize': 6.2,
    'legend.fontsize': 5.8, 'axes.linewidth': 0.6, 'axes.edgecolor': '#333333',
    'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
    'xtick.major.size': 2.2, 'ytick.major.size': 2.2,
    'xtick.color': '#333333', 'ytick.color': '#333333',
    'legend.frameon': False, 'figure.facecolor': 'white', 'savefig.facecolor': 'white',
})

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
ROOT = os.path.join(BASE, r'08_manuscript\v49_high_density')
ST = os.path.join(ROOT, 'source_tables')
OUT = os.path.join(ROOT, 'figures_main')
IND = os.path.join(BASE, r'optimization_v8_public_validation\results\spatial_independent_validation')

C = {
    'itg': '#2F6B8A', 'arpc': '#C45A3C', 'actr': '#7B8B6F',
    'navy': '#243B53', 'teal': '#2A9D8F', 'orange': '#E76F51',
    'gold': '#D9A441', 'grey': '#8D99AE', 'light': '#DDE5ED',
    'purple': '#7B4FA0', 'red': '#B03A2E',
}


def tag(fig, ax, letter, x=0.012, dy=0.008, size=11):
    pos = ax.get_position()
    fig.text(x, pos.y1 + dy, letter, fontsize=size, fontweight='bold',
             va='bottom', ha='left', color='#111111')


def style_ax(ax):
    for s in ['top', 'right']:
        ax.spines[s].set_visible(False)


# ---------------- data ----------------
ind = pd.read_csv(os.path.join(IND, 'ind_spatial_spot_level.csv.gz'),
                  usecols=['SpotType', 'MPscore_z', 'ITGB1_z', 'ARPC1B_z', 'ACTR2_z'])
features = [('MPscore_z', 'MPscore'), ('ITGB1_z', 'ITGB1'), ('ARPC1B_z', 'ARPC1B'), ('ACTR2_z', 'ACTR2')]

weight = pd.read_csv(os.path.join(ST, 'v41_weighting_scheme_ranges.csv'))
summary = pd.read_csv(os.path.join(ST, 'v41_ind_all_gene_malignant_normal_summary.csv'))
mod = pd.read_csv(os.path.join(ST, 'v40_module_signed_mp_score.csv'))

fig = plt.figure(figsize=(7.2, 6.15))
gs = fig.add_gridspec(2, 2, width_ratios=[1.10, 1.0], height_ratios=[1.0, 1.02],
                      hspace=0.40, wspace=0.54, left=0.105, right=0.985,
                      top=0.945, bottom=0.095)
axA = fig.add_subplot(gs[0, 0])
axB = fig.add_subplot(gs[0, 1])
axC = fig.add_subplot(gs[1, 0])
axD = fig.add_subplot(gs[1, 1])

# ---------------- A: spot-level distributions ----------------
pos = np.arange(len(features))
for j, st in enumerate(['Normal', 'Malignant']):
    col = C['itg'] if st == 'Normal' else C['arpc']
    vals = [ind.loc[ind.SpotType == st, f].dropna().values for f, _ in features]
    bp = axA.boxplot(vals, positions=pos + (j - 0.5) * 0.34, widths=0.28,
                     patch_artist=True, showfliers=False,
                     medianprops=dict(color='#111111', lw=0.9),
                     whiskerprops=dict(color='#333333', lw=0.6),
                     capprops=dict(color='#333333', lw=0.6),
                     boxprops=dict(lw=0.6, edgecolor='#333333'))
    for b in bp['boxes']:
        b.set_facecolor(col)
        b.set_alpha(0.88)
axA.set_xticks(pos)
axA.set_xticklabels([n for _, n in features])
axA.set_ylabel('Spot z-score')
axA.set_xlabel('')
axA.set_ylim(-3.35, 4.6)
axA.axhline(0, color='#C7CDD4', lw=0.5, ls='-', zorder=0)
axA.text(1, -0.95, '76–79% at floor', fontsize=5.2, color='#555555',
         ha='center', va='top')
axA.legend(handles=[Patch(facecolor=C['itg'], edgecolor='#333333', lw=0.5, label='Normal'),
                    Patch(facecolor=C['arpc'], edgecolor='#333333', lw=0.5, label='Malignant')],
           loc='upper right', ncol=2, fontsize=5.8, handlelength=0.9,
           columnspacing=0.8, borderaxespad=0.2)
style_ax(axA)

# ---------------- B: weighting-scheme ranges ----------------
schemes = [
    ('unweighted', 'Unweighted', C['grey'], 'o', -0.24),
    ('depth_weighted', 'Depth-weighted', C['itg'], 's', -0.08),
    ('common_window_5k_15k', 'Common 5k–15k', C['gold'], '^', 0.08),
    ('nCount_decile_permutation', 'nCount-decile', C['purple'], 'D', 0.24),
]
order = ['ITGB1', 'ARPC1B', 'ACTR2', 'MPscore']
weight = weight.set_index('feature').loc[order].reset_index()
ys = np.arange(len(order))[::-1]
for gene, yy in zip(order, ys):
    row = weight[weight['feature'] == gene].iloc[0]
    lo, hi = row['min'], row['max']
    axB.plot([lo, hi], [yy, yy], color='#C9D0D7', lw=1.5, zorder=1, solid_capstyle='round')
    for key, label, col, mk, off in schemes:
        v = row[key]
        axB.plot(v, yy + off, marker=mk, ms=4.0, color=col, mec='white', mew=0.35, zorder=3)
axB.set_yticks(ys)
axB.set_yticklabels(order)
axB.set_xlabel('Malignant − normal difference')
axB.set_ylabel('')
axB.axvline(0, color='#999999', lw=0.6, ls=(0, (2, 2)), zorder=0)
axB.set_xlim(-0.55, 0.62)
axB.set_ylim(-0.6, len(order) - 0.4)
axB.legend(handles=[Line2D([0], [0], marker=mk, color='none', markerfacecolor=col,
                           markeredgecolor='white', markeredgewidth=0.3, ms=4.0, label=label)
                    for _, label, col, mk, _ in schemes],
           loc='upper right', ncol=2, fontsize=5.3, handletextpad=0.25,
           columnspacing=0.7, borderaxespad=0.1)
style_ax(axB)

# ---------------- C: transcriptome-wide standardized-difference distribution ----------------
stats = pd.read_csv(os.path.join(ST, 'v46_mp_distribution_stats.csv'))
mp = float(stats.loc[stats['metric'] == 'unweighted_standardized_diff_mp', 'value'].iloc[0])
vals = summary['standardized_diff'].dropna().values
axC.hist(vals, bins=180, range=(-3.2, 3.2), color=C['itg'], alpha=0.65,
         edgecolor='none', density=True, zorder=2)
axC.axvline(0, color='#999999', lw=0.55, zorder=1)
axC.axvline(mp, color=C['arpc'], lw=1.3, zorder=4)
ymax = axC.get_ylim()[1]
axC.text(mp + 0.06, ymax * 0.92, 'MPscore', color=C['arpc'], fontsize=6.2,
         fontweight='bold', va='top', ha='left')
axC.set_xlim(-3.2, 3.2)
axC.set_xlabel('Unweighted standardized difference (malignant − normal)')
axC.set_ylabel('Gene density')
style_ax(axC)

# ---------------- D: module-level depth-weighted vs linear epithelial-adjusted WLS ----------------
mod = mod[mod['score_id'].str.startswith('module_')].copy()
short = {'A': 'A Upstream signalling', 'B': 'B Cytoskeleton/protrusion',
         'C': 'C Phospholipid metabolism', 'D': 'D Maturation/trafficking',
         'E': 'E Adhesion/microenvironment', 'F': 'F Transcriptional/stress'}
mod['lab'] = mod['score_id'].str.replace('module_', '', regex=False).map(short)
mod = mod.iloc[::-1].reset_index(drop=True)
my = np.arange(len(mod))
for yy, (_, r) in zip(my, mod.iterrows()):
    axD.plot([r['ci_low'], r['ci_high']], [yy + 0.13, yy + 0.13], color='#C9D0D7', lw=1.2, zorder=1)
    axD.plot(r['depth_weighted_diff'], yy + 0.13, 'o', ms=3.8, color=C['itg'], mec='white', mew=0.3, zorder=3)
    se = r['wls_epithelial_se']
    axD.plot([r['wls_epithelial_beta'] - 1.96 * se, r['wls_epithelial_beta'] + 1.96 * se],
             [yy - 0.13, yy - 0.13], color='#C9D0D7', lw=1.2, zorder=1)
    axD.plot(r['wls_epithelial_beta'], yy - 0.13, 'o', ms=3.8, color=C['purple'], mec='white', mew=0.3, zorder=3)
axD.axvline(0, color='#999999', lw=0.6, ls=(0, (2, 2)), zorder=0)
axD.set_yticks(my)
axD.set_yticklabels(mod['lab'].tolist(), fontsize=5.8)
axD.set_xlabel('Standardized difference (95% CI)')
axD.set_ylabel('')
axD.legend(handles=[Line2D([0], [0], marker='o', color='none', markerfacecolor=C['itg'],
                           markeredgecolor='white', ms=4.0, label='Depth-weighted'),
                    Line2D([0], [0], marker='o', color='none', markerfacecolor=C['purple'],
                           markeredgecolor='white', ms=4.0, label='Linear epithelial-adjusted WLS')],
           loc='lower center', bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=5.5,
           handletextpad=0.25, columnspacing=0.8, borderaxespad=0.0)
axD.set_xlim(-0.38, 0.50)
axD.set_ylim(-0.55, len(mod) - 0.45)
style_ax(axD)

tag(fig, axA, 'A', x=0.012)
tag(fig, axB, 'B', x=0.555)
tag(fig, axC, 'C', x=0.012)
tag(fig, axD, 'D', x=0.555)

for ext in ['png', 'pdf']:
    fig.savefig(os.path.join(OUT, 'Fig5_spatial_transcriptomics.' + ext), dpi=300)
plt.close(fig)
print('saved Fig5 v49')
