# -*- coding: utf-8 -*-
"""Fig3 v38: public single-cell context only (GSE168652 and GSE171894).

No unpublished companion resources, no cell-level P values, no in-panel titles.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
OUT = os.path.join(BASE, r'08_manuscript\v39_high_density\figures_main')
SCR = os.path.join(BASE, r'optimization_v8_public_validation\results\public_scRNA')
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 7.0,
    'axes.linewidth': 0.6, 'axes.edgecolor': '#333333',
    'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
    'xtick.major.size': 2.2, 'ytick.major.size': 2.2,
    'xtick.labelsize': 6.2, 'ytick.labelsize': 6.2,
    'legend.fontsize': 5.8, 'legend.frameon': False,
    'figure.dpi': 300, 'savefig.dpi': 300, 'savefig.bbox': None,
})

C_NOR = '#2B6CB0'
C_MAL = '#C8532B'
C_TEAL = '#1F7A7A'
C_GREY = '#6B7280'

CELLS = ['Epithelial', 'Macrophage', 'Fibroblast', 'Endothelial', 'SMC',
         'B/Plasma', 'T cell', 'Neutrophil', 'Mast']
GENES = ['ITGB1', 'ARPC1B', 'ACTR2']
FEATS = ['ITGB1', 'ARPC1B', 'ACTR2', 'MPscore']


def tag(fig, ax, letter, x=0.012, dy=0.008, size=11):
    y = ax.get_position().y1 + dy
    fig.text(x, y, letter, fontsize=size, fontweight='bold', va='top', ha='left')


def clean_ax(ax):
    for s in ['top', 'right']:
        ax.spines[s].set_visible(False)


d168 = pd.read_csv(os.path.join(SCR, 'GSE168652_tumor_vs_normal_by_celltype.csv'))
g171 = pd.read_csv(os.path.join(SCR, 'GSE171894_donor_celltype_means.csv'))

fig = plt.figure(figsize=(7.2, 6.15))

axA = fig.add_axes([0.105, 0.575, 0.400, 0.355])
axB = fig.add_axes([0.640, 0.575, 0.330, 0.355])
axC = fig.add_axes([0.130, 0.105, 0.380, 0.335])
axD = fig.add_axes([0.705, 0.115, 0.255, 0.315])
for ax in [axA, axB, axC, axD]:
    clean_ax(ax)

# ---------------- A: GSE168652 tumour dot plot ----------------
norm = Normalize(vmin=0.0, vmax=1.2)
cmap = plt.get_cmap('OrRd')
for yi, gene in enumerate(GENES[::-1]):
    for xi, ct in enumerate(CELLS):
        row = d168[(d168.cell_type == ct) & (d168.feature == gene)]
        if row.empty:
            continue
        r = row.iloc[0]
        axA.scatter(xi, yi, s=8 + 55 * r.pct_tumor, color=cmap(norm(r.mean_tumor)),
                    edgecolor='#333333', linewidth=0.3, zorder=3)
axA.set_xlim(-0.6, len(CELLS) - 0.4)
axA.set_ylim(-0.6, len(GENES) - 0.4)
axA.set_xticks(range(len(CELLS)))
axA.set_xticklabels(CELLS, rotation=35, ha='right', rotation_mode='anchor')
axA.set_yticks(range(len(GENES)))
axA.set_yticklabels(GENES[::-1])
axA.set_ylabel('Candidate')
axA.set_xlabel('Cell type (GSE168652 tumour)')
axA.tick_params(axis='both', length=2)
sm = ScalarMappable(norm=norm, cmap=cmap)
sm.set_array([])
cax = fig.add_axes([0.518, 0.615, 0.011, 0.270])
cb = fig.colorbar(sm, cax=cax)
cb.set_label('Mean expression', fontsize=5.8, labelpad=2)
cb.ax.tick_params(labelsize=5.2, length=1.8, width=0.4)

# ---------------- B: GSE168652 ARPC1B paired means ----------------
sub = d168[d168.feature == 'ARPC1B'].set_index('cell_type').loc[CELLS]
ys = np.arange(len(CELLS))[::-1]
for y, ct in zip(ys, CELLS):
    r = sub.loc[ct]
    axB.plot([r.mean_normal, r.mean_tumor], [y, y], color='#B8C0CC', lw=1.0, zorder=1)
    axB.scatter(r.mean_normal, y, s=18, color=C_NOR, zorder=3, linewidths=0)
    axB.scatter(r.mean_tumor, y, s=18, color=C_MAL, zorder=3, linewidths=0)
axB.set_xlim(-0.02, 1.18)
axB.set_ylim(-0.6, len(CELLS) - 0.4)
axB.set_yticks(ys)
axB.set_yticklabels([])
axB.tick_params(axis='y', length=0)
axB.set_xlabel('Mean ARPC1B expression')
axB.set_ylabel('')

# ---------------- C: GSE171894 donor-averaged heatmap ----------------
mat = g171.groupby('cell_type')[['ITGB1_mean', 'ARPC1B_mean', 'ACTR2_mean', 'MPscore_mean']].mean().loc[CELLS]
mat = mat[['ITGB1_mean', 'ARPC1B_mean', 'ACTR2_mean', 'MPscore_mean']].T.values  # 4 x 9
im = axC.imshow(mat, aspect='auto', cmap='OrRd', vmin=0.0, vmax=0.55)
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        axC.text(j, i, f'{mat[i, j]:.2f}', ha='center', va='center', fontsize=5.1,
                 color='black' if mat[i, j] < 0.40 else 'white')
axC.set_xticks(range(len(CELLS)))
axC.set_xticklabels(CELLS, rotation=35, ha='right', rotation_mode='anchor')
axC.set_yticks(range(len(FEATS)))
axC.set_yticklabels(FEATS)
axC.set_xlabel('Cell type (GSE171894, 4 tumours)')
axC.tick_params(axis='both', length=0)
for s in ['top', 'right', 'left', 'bottom']:
    axC.spines[s].set_visible(False)
cax2 = fig.add_axes([0.518, 0.145, 0.011, 0.245])
cb2 = fig.colorbar(im, cax=cax2)
cb2.set_label('Mean expression', fontsize=5.8, labelpad=2)
cb2.ax.tick_params(labelsize=5.2, length=1.8, width=0.4)

# ---------------- D: GSE171894 donor-level ARPC1B ----------------
for donor, grp in g171.groupby('sample'):
    epi = grp.loc[grp.cell_type == 'Epithelial', 'ARPC1B_mean'].iloc[0]
    mac = grp.loc[grp.cell_type == 'Macrophage', 'ARPC1B_mean'].iloc[0]
    axD.plot([0, 1], [epi, mac], color=C_GREY, lw=0.8, alpha=0.55, zorder=1)
    axD.scatter(0, epi, s=24, color=C_NOR, zorder=3, linewidths=0.5, edgecolors='white')
    axD.scatter(1, mac, s=24, color=C_MAL, zorder=3, linewidths=0.5, edgecolors='white')
axD.set_xlim(-0.35, 1.35)
axD.set_ylim(0.0, 0.62)
axD.set_xticks([0, 1])
axD.set_xticklabels(['Epithelial', 'Macrophage'])
axD.set_ylabel('ARPC1B mean expression')
axD.set_xlabel('GSE171894 (4 tumours)')
axD.spines['bottom'].set_bounds(-0.35, 1.35)

tag(fig, axA, 'A', x=0.012)
tag(fig, axB, 'B', x=0.555)
tag(fig, axC, 'C', x=0.012)
tag(fig, axD, 'D', x=0.625)

for ext in ['png', 'pdf']:
    fig.savefig(os.path.join(OUT, 'Fig3_public_single_cell.' + ext), dpi=300)
plt.close(fig)
print('saved Fig3 v38')