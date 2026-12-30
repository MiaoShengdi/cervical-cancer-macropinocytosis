# -*- coding: utf-8 -*-
"""Rebuild Figure 4 for v47.

Panels A-C are unchanged from v39; panel D uses v47 GSE44001 primary
complete-case adjusted estimates (n = 286) for the three core candidates.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
ROOT = os.path.join(BASE, r'08_manuscript\v47_high_density')
OUT = os.path.join(ROOT, 'figures_main')
ST = os.path.join(ROOT, 'source_tables')
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 7.0,
    'axes.linewidth': 0.6, 'axes.edgecolor': '#333333',
    'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
    'xtick.major.size': 2.2, 'ytick.major.size': 2.2,
    'xtick.labelsize': 6.2, 'ytick.labelsize': 6.2,
    'legend.fontsize': 5.8, 'legend.frameon': False,
    'figure.dpi': 300, 'savefig.dpi': 300,
    'savefig.bbox': None,
})
C = {'itg': '#2F6B8A', 'arpc': '#C45A3C', 'actr': '#7B8B6F',
     'navy': '#243B53', 'teal': '#2A9D8F', 'orange': '#E76F51',
     'gold': '#D9A441', 'grey': '#8D99AE', 'light': '#DDE5ED'}
GENES = ['ITGB1', 'ARPC1B', 'ACTR2']
GENE_COL = {'ITGB1': C['itg'], 'ARPC1B': C['arpc'], 'ACTR2': C['actr']}


def tag(fig, ax, letter, x=0.012, dy=0.008, size=11):
    y = ax.get_position().y1 + dy
    fig.text(x, y, letter, fontsize=size, fontweight='bold', va='top', ha='left')


def save(fig, name):
    for ext in ['png', 'pdf']:
        fig.savefig(os.path.join(OUT, f'{name}.{ext}'), dpi=300)
    plt.close(fig)


def clean_ax(ax, left=True, bottom=True):
    for s in ['top', 'right']:
        ax.spines[s].set_visible(False)
    if not left:
        ax.spines['left'].set_visible(False)
    if not bottom:
        ax.spines['bottom'].set_visible(False)


def cbar_right(fig, im, ax, size=0.040, pad=0.025, label=None, tick=5.2, lab=5.8):
    cax = ax.inset_axes([1.0 + pad, 0.0, size, 1.0])
    cb = fig.colorbar(im, cax=cax)
    if label:
        cb.set_label(label, fontsize=lab, labelpad=2)
    cb.ax.tick_params(labelsize=tick, length=2, width=0.4)
    return cb


fig = plt.figure(figsize=(7.2, 5.9))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.0], width_ratios=[1.12, 1.0],
                      hspace=0.34, wspace=0.66, left=0.135, right=0.975, top=0.950, bottom=0.080)

# A HPA IHC categories
ax = fig.add_subplot(gs[0, 0])
hpa = pd.read_csv(os.path.join(BASE, r'optimization_v7_orthogonal\06_integration\tables\HPA_IHC_patient_annotations.csv'))
hpa['staining'] = pd.Categorical(hpa['staining'], categories=['Not detected', 'Low', 'Medium', 'High'], ordered=True)
counts = hpa.groupby(['gene', 'staining']).size().unstack(fill_value=0)
counts = counts.reindex(index=GENES, fill_value=0)
for c in ['Not detected', 'Low', 'Medium', 'High']:
    if c not in counts.columns:
        counts[c] = 0
counts = counts[['Not detected', 'Low', 'Medium', 'High']]
colors_stack = ['#D9D9D9', '#A8C3D9', '#5F8FAE', '#234B63']
bottom = np.zeros(3)
for c, col in zip(counts.columns, colors_stack):
    vals = counts[c].values
    ax.bar(range(3), vals, bottom=bottom, color=col, width=0.56, label=c)
    bottom += vals
ax.set_xticks(range(3)); ax.set_xticklabels(counts.index, fontsize=6.4)
ax.set_ylabel('Patient-antibody records (n)', labelpad=2)
ax.set_ylim(0, 37)
ax.legend(loc='upper right', fontsize=5.0, handlelength=1.0, handletextpad=0.4, borderaxespad=0.2)
clean_ax(ax)
tag(fig, ax, 'A')

# B ProteinTalks paired
ax = fig.add_subplot(gs[0, 1])
pt = pd.read_csv(os.path.join(BASE, r'optimization_v7_orthogonal\06_integration\tables\HPA_ProteinTalks_pairs.csv'))
sub = pt[pt['gene'].isin(['ARPC1B', 'ACTR2'])]
for i, g in enumerate(['ARPC1B', 'ACTR2']):
    d = sub[sub['gene'] == g]
    for _, row in d.iterrows():
        ax.plot([i - 0.16, i + 0.16], [row['nontumor_log2'], row['tumor_log2']],
                color='#B0B0B0', lw=0.35, alpha=0.75, zorder=1)
    ax.scatter([i - 0.16] * len(d), d['nontumor_log2'], s=4, color=C['grey'], zorder=2)
    ax.scatter([i + 0.16] * len(d), d['tumor_log2'], s=4,
               color=C['arpc'] if g == 'ARPC1B' else C['actr'], zorder=3)
    ax.plot([i - 0.16, i + 0.16], [d['nontumor_log2'].mean(), d['tumor_log2'].mean()],
            color='#222222', lw=1.2, zorder=4)
ax.set_xticks([0, 1]); ax.set_xticklabels(['ARPC1B', 'ACTR2'], fontsize=6.4)
ax.set_ylabel('Protein abundance (log$_2$)', labelpad=2)
ax.set_xlim(-0.55, 1.55)
clean_ax(ax)
tag(fig, ax, 'B', x=0.525)

# C GSE168652 tumour vs normal difference
ax = fig.add_subplot(gs[1, 0])
ext = pd.read_csv(os.path.join(BASE, r'optimization_v8_public_validation\results\public_scRNA\GSE168652_tumor_vs_normal_by_celltype.csv'))
ct = ['B/Plasma', 'Endothelial', 'Epithelial', 'Fibroblast', 'Macrophage', 'Mast', 'Neutrophil', 'SMC', 'T cell']
piv = ext.pivot_table(index='cell_type', columns='feature', values='diff_mean').reindex(index=ct, columns=GENES)
im = ax.imshow(piv.values, cmap='RdBu_r', vmin=-0.7, vmax=0.9, aspect='auto')
ax.set_xticks(range(3)); ax.set_xticklabels(GENES, fontsize=6.4)
ax.set_yticks(range(len(ct))); ax.set_yticklabels(ct, fontsize=5.8)
for i in range(piv.shape[0]):
    for j in range(piv.shape[1]):
        v = piv.values[i, j]
        ax.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=4.8,
                color='white' if abs(v) > 0.55 else 'black')
for s in ax.spines.values():
    s.set_visible(False)
cbar_right(fig, im, ax, size=0.042, pad=0.03, label='Delta mean (tumour - normal)', tick=5.2, lab=5.6)
tag(fig, ax, 'C')

# D GSE44001 external DFS forest (v47 primary complete-case n = 286)
ax = fig.add_subplot(gs[1, 1])
dfs = pd.read_csv(os.path.join(ST, 'v47_gse44001_dfs_9genes.csv'))
rows = []
for g in GENES:
    r = dfs[dfs['gene'] == g].iloc[0]
    rows.append((f'{g} (uni)', g, float(r['HR_uni']), float(r['CI_low_uni']), float(r['CI_high_uni'])))
    rows.append((f'{g} (adj)', g, float(r['HR_adj']), float(r['CI_low_adj']), float(r['CI_high_adj'])))
for i, (lab, g, est, lo, hi) in enumerate(rows):
    col = GENE_COL[g]
    ax.plot([lo, hi], [i, i], color=col, lw=1.0)
    ax.plot(est, i, 'o', ms=4.0, color=col)
ax.axvline(1, color='#8A8A8A', lw=0.6, ls='--')
ax.set_xscale('log'); ax.set_xlim(0.55, 2.4)
ax.set_xticks([0.6, 0.8, 1.0, 1.5, 2.0])
ax.set_xticklabels(['0.6', '0.8', '1.0', '1.5', '2.0'], fontsize=5.6)
ax.xaxis.set_minor_locator(NullLocator()); ax.tick_params(axis='x', which='major', pad=2)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows], fontsize=5.4)
ax.invert_yaxis()
ax.set_xlabel('DFS hazard ratio (95% CI)', labelpad=2)
clean_ax(ax)
tag(fig, ax, 'D', x=0.525)

save(fig, 'Fig4_protein_external_validation')
print('saved Fig4 v47; panel D values:')
for r in rows:
    print(r)