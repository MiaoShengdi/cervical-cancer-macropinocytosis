# -*- coding: utf-8 -*-
"""Figure 6 (v48) — restyled to the journal-wide visual system used by
Figures 1-4 and 7: shared 7.2-in canvas, typography, spine weights, panel
letters and the shared blue/orange/teal/purple palette. All data, estimates,
confidence intervals and panel meanings are unchanged from v47.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 7.0,
    'axes.labelsize': 7.0, 'xtick.labelsize': 6.2, 'ytick.labelsize': 6.2,
    'legend.fontsize': 5.8, 'axes.linewidth': 0.6, 'axes.edgecolor': '#333333',
    'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
    'xtick.major.size': 2.2, 'ytick.major.size': 2.2,
    'xtick.color': '#333333', 'ytick.color': '#333333',
    'legend.frameon': False, 'figure.facecolor': 'white', 'savefig.facecolor': 'white',
    'savefig.bbox': None,
})

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
ROOT = os.path.join(BASE, r'08_manuscript\v48_high_density')
OUT = os.path.join(ROOT, 'figures_main')
IND = os.path.join(BASE, r'optimization_v8_public_validation\results\spatial_independent_validation')
os.makedirs(OUT, exist_ok=True)

C_BLUE = '#2F6B8A'
C_ORANGE = '#C45A3C'
C_TEAL = '#2A9D8F'
C_GREY = '#8D99AE'
C_PURP = '#7B4FA0'


def tag(fig, ax, letter, x=0.012, dy=0.008, size=11):
    pos = ax.get_position()
    fig.text(x, pos.y1 + dy, letter, fontsize=size, fontweight='bold',
             va='bottom', ha='left', color='#111111')


def clean_ax(ax):
    for s in ['top', 'right']:
        ax.spines[s].set_visible(False)


spots = pd.read_csv(os.path.join(IND, 'ind_spatial_spot_level_with_LOO.csv.gz'))
mod = pd.read_csv(os.path.join(IND, 'ind_marker_module_scores.csv.gz'))
d = spots.merge(mod, on='spot_id', how='inner', validate='one_to_one')

fig = plt.figure(figsize=(7.2, 6.05))

# Same 7.2-in canvas and explicit margins as Figures 3 and 4.
axA = fig.add_axes([0.085, 0.575, 0.420, 0.360])
axB = fig.add_axes([0.600, 0.575, 0.370, 0.360])
axC = fig.add_axes([0.290, 0.090, 0.305, 0.365])
axD = fig.add_axes([0.660, 0.090, 0.280, 0.365])
for ax in [axA, axB, axC, axD]:
    clean_ax(ax)

# ---------------- A: MPscore vs epithelial module ----------------
for typ, col in [('Normal', C_BLUE), ('Malignant', C_ORANGE)]:
    g = d[d.SpotType == typ]
    axA.scatter(g.Epithelial, g.MPscore_z, s=2.0, alpha=0.30, color=col,
                linewidths=0, rasterized=True)
bins = np.quantile(d.Epithelial, np.linspace(0, 1, 21))
bc = 0.5 * (bins[:-1] + bins[1:])
med = [d.loc[(d.Epithelial >= bins[i]) & (d.Epithelial <= bins[i + 1]), 'MPscore_z'].median()
       for i in range(20)]
axA.plot(bc, med, color='#111111', lw=1.1, marker='o', ms=2.4, label='Binned median')
axA.set_xlabel('Epithelial marker-module score')
axA.set_ylabel('MPscore (z-score)')
axA.legend(loc='lower right', handlelength=1.2, borderaxespad=0.2)

# ---------------- B: epithelial module by SpotType ----------------
data = [d.loc[d.SpotType == 'Normal', 'Epithelial'].values,
        d.loc[d.SpotType == 'Malignant', 'Epithelial'].values]
parts = axB.violinplot(data, positions=[1, 2], widths=0.72, showmeans=False,
                       showmedians=False, showextrema=False)
for pc, col in zip(parts['bodies'], [C_BLUE, C_ORANGE]):
    pc.set_facecolor(col)
    pc.set_edgecolor(col)
    pc.set_linewidth(0.6)
    pc.set_alpha(0.30)
bp = axB.boxplot(data, positions=[1, 2], widths=0.16, patch_artist=True,
                 showfliers=False, medianprops=dict(color='#111111', lw=0.9),
                 whiskerprops=dict(color='#333333', lw=0.6),
                 capprops=dict(color='#333333', lw=0.6))
for patch, col in zip(bp['boxes'], [C_BLUE, C_ORANGE]):
    patch.set_facecolor('white')
    patch.set_edgecolor(col)
    patch.set_linewidth(0.7)
axB.set_xticks([1, 2])
axB.set_xticklabels(['Normal', 'Malignant'])
axB.set_ylabel('Epithelial marker-module score')

# ---------------- C: MPscore across adjustment models ----------------
models = [
    ('Depth-only overlap (all spots)', 0.2698, 0.1974, 0.3438),
    ('Harmonic restricted (deciles 2–8; primary)', 0.1765, 0.0966, 0.2558),
    ('Restricted depth-overlap WLS', 0.2386, 0.1469, 0.3290),
    ('Restricted OLS + decile FE', 0.3393, 0.2617, 0.4169),
    ('OLS depth + decile FE (all spots)', 0.2615, 0.1898, 0.3332),
    ('WLS + linear epithelial adj. (all spots)', -0.1877, -0.2488, -0.1266),
    ('Unweighted mean, 10 deciles', -0.0059, None, None),
]
ys = np.arange(len(models))[::-1]
for y, (lab, est, lo, hi) in zip(ys, models):
    col = C_TEAL if est > 0 else C_ORANGE
    if lo is not None:
        axC.plot([lo, hi], [y, y], color=col, lw=1.1)
    axC.plot(est, y, marker='o', ms=3.6, color=col, mec='white', mew=0.3)
axC.axvline(0, color='#555555', lw=0.7, ls=(0, (2, 2)))
axC.set_yticks(ys)
axC.set_yticklabels([m[0] for m in models], fontsize=5.5)
axC.set_xlabel('Malignant − normal MPscore difference (95% CI)')
axC.set_xlim(-0.32, 0.46)
axC.tick_params(axis='y', length=0)

# ---------------- D: candidate differences in full and restricted regions ----------------
genes = [
    ('ITGB1', [(-0.1876, -0.2568, -0.1120), (-0.1656, -0.2467, -0.0878), (-0.1086, -0.1978, -0.0194)]),
    ('ARPC1B', [(-0.4682, -0.5447, -0.3863), (-0.0643, -0.1417, 0.0154), (-0.1044, -0.2020, -0.0068)]),
    ('ACTR2', [(-0.2849, -0.3588, -0.2102), (-0.0396, -0.1208, 0.0403), (-0.0719, -0.1676, 0.0238)]),
]
offsets = [0.18, 0.0, -0.18]
cols = [C_GREY, C_TEAL, C_PURP]
for i, (gene, ests) in enumerate(genes):
    y0 = len(genes) - 1 - i
    for (est, lo, hi), off, col in zip(ests, offsets, cols):
        axD.plot([lo, hi], [y0 + off, y0 + off], color=col, lw=1.0)
        axD.plot(est, y0 + off, marker='o', ms=3.4, color=col, mec='white', mew=0.3)
axD.axvline(0, color='#555555', lw=0.7, ls=(0, (2, 2)))
axD.set_yticks(range(len(genes))[::-1])
axD.set_yticklabels([g[0] for g in genes], fontsize=6.6)
axD.set_xlabel('Malignant − normal difference\n(95% CI)')
axD.set_xlim(-0.62, 0.10)
axD.tick_params(axis='y', length=0)
handles = [Line2D([0], [0], marker='o', color='none', markerfacecolor=c, markersize=4, label=l)
           for c, l in zip(cols, ['Depth-only (all spots)', 'Restricted harmonic (deciles 2–8)', 'Restricted OLS + decile FE'])]
axD.legend(handles=handles, loc='lower left', bbox_to_anchor=(0.0, 1.01), borderaxespad=0,
           handletextpad=0.3, labelspacing=0.25, fontsize=5.4)

tag(fig, axA, 'A', x=0.012)
tag(fig, axB, 'B', x=0.555)
tag(fig, axC, 'C', x=0.012)
tag(fig, axD, 'D', x=0.600)

for ext in ['png', 'pdf']:
    fig.savefig(os.path.join(OUT, 'Fig6_epithelial_sensitivity.' + ext), dpi=300)
plt.close(fig)
print('saved Fig6 v48')
