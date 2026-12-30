# -*- coding: utf-8 -*-
"""Figure 1 (v49): study design and bulk discovery.

Layout-only revision of the v48 Figure 1:
- panel A is widened across the canvas so every workflow box fits its text;
- panels C and D have equal axes width;
- panel E spans the full width with three equal panels aligned at both ends;
- vertical gaps between rows B, C/D and E are enlarged (canvas height 8.75 in).

All data, model estimates, labels, statistics, colours and fonts are unchanged.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

BASE = r'E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261'
OUT = os.path.join(BASE, r'08_manuscript\v49_high_density\figures_main')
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
    """Panel letter in figure coordinates; y follows the panel top."""
    y = ax.get_position().y1 + dy
    fig.text(x, y, letter, fontsize=size, fontweight='bold', va='top', ha='left')


def clean_ax(ax, left=True, bottom=True):
    for s in ['top', 'right']:
        ax.spines[s].set_visible(False)
    if not left:
        ax.spines['left'].set_visible(False)
    if not bottom:
        ax.spines['bottom'].set_visible(False)


# ---------------------------------------------------------------------
# Figure geometry (fig units; W=7.2 in, H=8.75 in)
# ---------------------------------------------------------------------
W, H = 7.2, 8.75
fig = plt.figure(figsize=(W, H))

# Shared horizontal frame for analysis rows B, C/D, E
LEFT, RIGHT = 0.190, 0.975
ROW_W = RIGHT - LEFT

# A: workflow schematic across the full canvas width
ax_a = fig.add_axes([0.012, 0.866, 0.963, 0.088])
ax_a.set_xlim(0, 10); ax_a.set_ylim(0, 1.95); ax_a.axis('off')
boxes = [
    (0.055, 'Bulk', 'CSCC screen + sensitivity\nADC discovery + extension'),
    (2.665, 'Single-cell', 'public scRNA context\nGSE168652 | GSE171894'),
    (5.275, 'Spatial', 'GSE208654 (4 stages)\nsingle Stereo-seq section'),
    (7.885, 'Checks', 'TCGA | HPA | survival\nreplication audit'),
]
w, h, y0 = 2.06, 1.36, 0.30
cols = ['#E8EEF3', '#EAF2EB', '#F6EEE6', '#EFEAF2']
for i, (x0, title, sub) in enumerate(boxes):
    ax_a.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle='round,pad=0.02,rounding_size=0.08',
                                  linewidth=0.8, edgecolor='#43505C', facecolor=cols[i]))
    ax_a.text(x0 + w / 2, y0 + h * 0.68, title, ha='center', va='center',
              fontsize=8.0, fontweight='bold', color='#1F2933')
    ax_a.text(x0 + w / 2, y0 + h * 0.30, sub, ha='center', va='center',
              fontsize=5.6, color='#33414D', linespacing=1.25)
    if i < len(boxes) - 1:
        ax_a.add_patch(FancyArrowPatch((x0 + w + 0.04, y0 + h / 2), (x0 + w + 0.50, y0 + h / 2),
                                       arrowstyle='-|>', mutation_scale=8, linewidth=0.9,
                                       color='#4A5560'))
tag(fig, ax_a, 'A')

# B: forest plot of meta-analysis
ax_b = fig.add_axes([LEFT, 0.585, ROW_W, 0.229])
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
        ax_b.errorbar(est, y, xerr=1.96 * se, fmt='o', ms=4.0, color=GENE_COL[g],
                      ecolor=GENE_COL[g], elinewidth=0.9, capsize=2, capthick=0.6)
        ys.append(y); ylabels.append(f'{lab} | {g} (k={int(row["k"])})')
        y -= 1
    y -= 0.5
ax_b.axvline(0, color='#8A8A8A', lw=0.6, ls='--')
ax_b.set_yticks(ys); ax_b.set_yticklabels(ylabels, fontsize=5.8)
ax_b.set_xlabel('log$_2$ fold change (tumour vs normal)', labelpad=2)
ax_b.set_xlim(-1.0, 2.45)
ax_b.set_ylim(-9.85, 0.85)
clean_ax(ax_b)
tag(fig, ax_b, 'B')

# C: per-cohort heterogeneity heatmap + D: GSE63514 progression (equal widths)
row_bottom, row_height = 0.319, 0.187
equal_w = 0.3300
ax_c = fig.add_axes([LEFT, row_bottom, equal_w, row_height])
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
im = ax_c.imshow(mat.values, cmap='RdBu_r', vmin=-1.2, vmax=1.6, aspect='auto')
ax_c.set_xticks(range(mat.shape[1]))
ax_c.set_xticklabels(xlabels, fontsize=4.9, linespacing=0.95)
ax_c.set_yticks(range(len(GENES))); ax_c.set_yticklabels(GENES, fontsize=6.2)
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        v = mat.values[i, j]
        if np.isnan(v):
            ax_c.text(j, i, '—', ha='center', va='center', fontsize=5.0, color='#888888')
        else:
            ax_c.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=4.8,
                      color='black' if abs(v) < 0.95 else 'white')
# Compact colorbar between C and D; label above the bar to keep the gutter clean.
cax = fig.add_axes([0.5245, row_bottom, 0.0115, row_height])
cb = fig.colorbar(im, cax=cax)
cb.ax.set_title('log$_2$FC', fontsize=5.4, pad=1.5)
cb.ax.tick_params(labelsize=5.0, length=2, width=0.4, pad=1.2)
for s in ax_c.spines.values():
    s.set_visible(False)
tag(fig, ax_c, 'C')

ax_d = fig.add_axes([0.6450, row_bottom, equal_w, row_height])
prog = pd.read_csv(os.path.join(BASE, r'optimization_v4\04_external_validation\tables\table_GSE63514_target_stage.csv'))
stages = ['Normal', 'CIN1', 'CIN2', 'CIN3', 'Cancer']
xpos = np.arange(len(stages))
for g in GENES:
    d = prog[prog['target'] == g].set_index('group').reindex(stages)
    base_m = d.loc['Normal', 'mean']; base_s = d.loc['Normal', 'sd']
    yv = (d['mean'] - base_m) / base_s
    ye = d['sd'] / base_s
    ax_d.errorbar(xpos, yv, yerr=ye, fmt='o-', ms=3.0, lw=1.0, capsize=1.8, color=GENE_COL[g], label=g)
ax_d.axhline(0, color='#999999', lw=0.5, ls='--')
ax_d.set_xticks(xpos); ax_d.set_xticklabels(['Nor', 'CIN1', 'CIN2', 'CIN3', 'Ca'], fontsize=5.6)
ax_d.set_ylabel('Mean (normal SD units)', fontsize=5.8, labelpad=1.5)
ax_d.set_ylim(-1.2, 2.7)
ax_d.legend(loc='upper left', fontsize=4.6, ncol=3, handlelength=1.0, labelspacing=0.25,
            columnspacing=0.6, borderaxespad=0.15)
clean_ax(ax_d)
tag(fig, ax_d, 'D', x=0.611)

# E: pathway concordance between GSE63514 and TCGA (3 equal panels, justified to frame)
E_LEFT, E_RIGHT = 0.055, 0.975
E_GAP = 0.060
E_W = (E_RIGHT - E_LEFT - 2 * E_GAP) / 3
E_BOTTOM, E_HEIGHT = 0.064, 0.180
pwconc = pd.read_csv(os.path.join(BASE, r'optimization_v4\04_external_validation\tables\table_GSE63514_vs_TCGA_pathway_cor.csv'))
for j, g in enumerate(GENES):
    axe = fig.add_axes([E_LEFT + j * (E_W + E_GAP), E_BOTTOM, E_W, E_HEIGHT])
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

for ext in ['png', 'pdf']:
    fig.savefig(os.path.join(OUT, f'Fig1_study_design_bulk.{ext}'), dpi=300)
plt.close(fig)
print('saved Fig1 v49 to', OUT)

