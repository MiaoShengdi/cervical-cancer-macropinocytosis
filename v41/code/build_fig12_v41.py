# -*- coding: utf-8 -*-
"""Build clean, submission-format main figures (v22/v22) from archived result tables.

Layout rules:
- fixed 7.2 in width and explicit figure margins (no bbox-tight cropping);
- every panel keeps its GridSpec cell (colorbars are inset axes, never steal space);
- panel letters are placed in figure coordinates at fixed column positions;
- shared fonts, spine weights, gutters and row spacing across figures.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import NullLocator

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
OUT = os.path.join(BASE, r'08_manuscript\v41_high_density\figures_main')
os.makedirs(OUT, exist_ok=True)
OUTSUPP = os.path.join(BASE, r'08_manuscript\v41_high_density\figures_supp')
os.makedirs(OUTSUPP, exist_ok=True)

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
    """Panel letter in figure coordinates; y follows the panel top."""
    y = ax.get_position().y1 + dy
    fig.text(x, y, letter, fontsize=size, fontweight='bold', va='top', ha='left')


def save(fig, name):
    for ext in ['png', 'pdf']:
        fig.savefig(os.path.join(OUT, f'{name}.{ext}'), dpi=300)
    plt.close(fig)


def save_supp(fig, name):
    for ext in ['png', 'pdf']:
        fig.savefig(os.path.join(OUTSUPP, f'{name}.{ext}'), dpi=300)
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


# =====================================================================
# Figure 1. Study design and bulk discovery
# =====================================================================
fig = plt.figure(figsize=(7.2, 7.9))
outer = fig.add_gridspec(4, 1, height_ratios=[0.42, 1.15, 0.95, 0.90], hspace=0.27,
                         left=0.190, right=0.975, top=0.950, bottom=0.055)

# A: workflow schematic
ax = fig.add_subplot(outer[0])
ax.set_xlim(0, 10); ax.set_ylim(0, 1.95); ax.axis('off')
boxes = [
    (0.15, 'Bulk', 'CSCC k=3 | ADC k=2\n+ external ADC'),
    (2.75, 'Single-cell', 'public scRNA context\nGSE168652 | GSE171894'),
    (5.35, 'Spatial', 'GSE208654 (4 stages)\nsingle Stereo-seq section'),
    (7.95, 'Checks', 'TCGA | HPA | survival\nreplication audit'),
]
w, h, y0 = 1.75, 1.35, 0.33
cols = ['#E8EEF3', '#EAF2EB', '#F6EEE6', '#EFEAF2']
for i, (x0, title, sub) in enumerate(boxes):
    ax.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle='round,pad=0.02,rounding_size=0.08',
                                linewidth=0.8, edgecolor='#43505C', facecolor=cols[i]))
    ax.text(x0 + w / 2, y0 + h * 0.68, title, ha='center', va='center',
            fontsize=8.0, fontweight='bold', color='#1F2933')
    ax.text(x0 + w / 2, y0 + h * 0.30, sub, ha='center', va='center',
            fontsize=5.6, color='#33414D', linespacing=1.25)
    if i < len(boxes) - 1:
        ax.add_patch(FancyArrowPatch((x0 + w + 0.05, y0 + h / 2), (x0 + w + 0.42, y0 + h / 2),
                                     arrowstyle='-|>', mutation_scale=8, linewidth=0.9,
                                     color='#4A5560'))
tag(fig, ax, 'A')

# B: forest plot of meta-analysis
ax = fig.add_subplot(outer[1])
meta = pd.read_csv(os.path.join(BASE, r'optimization_v2\01_bulk_gene_level_meta\tables\candidate_recovery_meta.csv'))
sel = meta[meta['label'].isin(['CSCC_primary', 'ADC_discovery_GSE39001_GSE6473', 'ADC_extended_with_GSE145372'])].copy()
label_map = {'CSCC_primary': 'CSCC', 'ADC_discovery_GSE39001_GSE6473': 'ADC discovery',
             'ADC_extended_with_GSE145372': 'ADC extended'}
sel['grp'] = sel['label'].map(label_map)
order_labels = ['CSCC', 'ADC discovery', 'ADC extended']
ys = []; ylabels = []; y = 0
for lab in order_labels:
    for g in GENES:
        row = sel[(sel['grp'] == lab) & (sel['gene'] == g)].iloc[0]
        if pd.notna(row['logFC_random']) and pd.notna(row['SE_random']):
            est, se = row['logFC_random'], row['SE_random']
        else:
            est, se = row['logFC_fixed'], row['SE_fixed']
        ax.errorbar(est, y, xerr=1.96 * se, fmt='o', ms=4.0, color=GENE_COL[g],
                    ecolor=GENE_COL[g], elinewidth=0.9, capsize=2, capthick=0.6)
        ys.append(y); ylabels.append(f'{lab} | {g} (k={int(row["k"])})')
        y -= 1
    y -= 0.5
ax.axvline(0, color='#8A8A8A', lw=0.6, ls='--')
ax.set_yticks(ys); ax.set_yticklabels(ylabels, fontsize=5.8)
ax.set_xlabel('log$_2$ fold change (tumour vs normal)', labelpad=2)
ax.set_xlim(-1.0, 2.45)
ax.set_ylim(-9.85, 0.85)
clean_ax(ax)
tag(fig, ax, 'B')

# C: per-cohort heterogeneity heatmap + D: GSE63514 progression
ax_row = fig.add_subplot(outer[2]); ax_row.axis('off')
rp = ax_row.get_position()
ax = fig.add_axes([0.190, rp.y0, 0.355, rp.height])
pc = pd.read_csv(os.path.join(BASE, r'optimization_v2\01_bulk_gene_level_meta\tables\candidate_recovery_per_cohort.csv'))


def cohort_label(row):
    ds = row['dataset']
    if ds == 'GSE39001':
        return 'GSE39001_CSCC' if row['n_tumor'] == 29 else 'GSE39001_ADC'
    if ds == 'GSE6473':
        return 'GSE6473_CSCC' if row['n_tumor'] == 11 else 'GSE6473_ADC'
    if ds == 'GSE39001_GPL6244':
        return 'GSE39001-GPL6244'
    return ds


pc['cohort2'] = pc.apply(cohort_label, axis=1)
cols_order = ['GSE39001_CSCC', 'GSE9750', 'GSE7803', 'GSE6473_CSCC', 'GSE39001-GPL6244',
              'GSE39001_ADC', 'GSE6473_ADC', 'GSE145372']
xlabels = ['G39001\nCSCC', 'G9750\nCSCC', 'G7803\nCSCC', 'G6473\nCSCC', 'G39001\nGPL', 'G39001\nADC', 'G6473\nADC', 'G145372\nADC']
mat = pc.pivot_table(index='gene', columns='cohort2', values='logFC', aggfunc='mean')
mat = mat.reindex(index=GENES, columns=cols_order)
im = ax.imshow(mat.values, cmap='RdBu_r', vmin=-1.2, vmax=1.6, aspect='auto')
ax.set_xticks(range(mat.shape[1]))
ax.set_xticklabels(xlabels, fontsize=4.9, linespacing=0.95)
ax.set_yticks(range(len(GENES))); ax.set_yticklabels(GENES, fontsize=6.2)
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        v = mat.values[i, j]
        if np.isnan(v):
            ax.text(j, i, '—', ha='center', va='center', fontsize=5.0, color='#888888')
        else:
            ax.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=4.8,
                    color='black' if abs(v) < 0.95 else 'white')
cax = fig.add_axes([0.551, rp.y0, 0.012, rp.height])
cb = fig.colorbar(im, cax=cax)
cb.set_label('log$_2$FC', fontsize=5.4, labelpad=1.2)
cb.ax.tick_params(labelsize=5.0, length=2, width=0.4)
for s in ax.spines.values():
    s.set_visible(False)
tag(fig, ax, 'C')

ax = fig.add_axes([0.690, rp.y0, rp.x1 - 0.690, rp.height])
prog = pd.read_csv(os.path.join(BASE, r'optimization_v4\04_external_validation\tables\table_GSE63514_target_stage.csv'))
stages = ['Normal', 'CIN1', 'CIN2', 'CIN3', 'Cancer']
xpos = np.arange(len(stages))
for g in GENES:
    d = prog[prog['target'] == g].set_index('group').reindex(stages)
    base_m = d.loc['Normal', 'mean']; base_s = d.loc['Normal', 'sd']
    yv = (d['mean'] - base_m) / base_s
    ye = d['sd'] / base_s
    ax.errorbar(xpos, yv, yerr=ye, fmt='o-', ms=3.0, lw=1.0, capsize=1.8, color=GENE_COL[g], label=g)
ax.axhline(0, color='#999999', lw=0.5, ls='--')
ax.set_xticks(xpos); ax.set_xticklabels(['Nor', 'CIN1', 'CIN2', 'CIN3', 'Ca'], fontsize=5.6)
ax.set_ylabel('Mean (normal SD units)', fontsize=5.8, labelpad=2)
ax.set_ylim(-1.2, 2.7)
ax.legend(loc='upper left', fontsize=4.6, ncol=3, handlelength=1.0, labelspacing=0.25,
          columnspacing=0.6, borderaxespad=0.15)
clean_ax(ax)
tag(fig, ax, 'D', x=0.612)

# E: pathway concordance between GSE63514 and TCGA
e_gs = outer[3].subgridspec(1, 3, wspace=0.20)
pwconc = pd.read_csv(os.path.join(BASE, r'optimization_v4\04_external_validation\tables\table_GSE63514_vs_TCGA_pathway_cor.csv'))
for j, g in enumerate(GENES):
    axe = fig.add_subplot(e_gs[j])
    d = pwconc[pwconc['target'] == g].dropna(subset=['gse_rho', 'tcga_rho'])
    rval = np.corrcoef(d['gse_rho'], d['tcga_rho'])[0, 1]
    axe.scatter(d['gse_rho'], d['tcga_rho'], s=14, color=GENE_COL[g], alpha=0.75, edgecolor='none')
    axe.axhline(0, color='#BBBBBB', lw=0.45, ls='--'); axe.axvline(0, color='#BBBBBB', lw=0.45, ls='--')
    axe.set_xlim(-0.2, 1.0); axe.set_ylim(-0.3, 0.8)
    axe.set_title(f'{g}  r = {rval:.2f}', fontsize=6.5, fontweight='bold', pad=3)
    axe.tick_params(labelsize=5.1)
    if j == 0:
        axe.set_ylabel('TCGA-CESC rho', fontsize=5.8, labelpad=2)
        tag(fig, axe, 'E')
    axe.set_xlabel('GSE63514 rho', fontsize=5.6, labelpad=1)
    clean_ax(axe)
save(fig, 'Fig1_study_design_bulk')

