# -*- coding: utf-8 -*-
"""Build clean, submission-format main figures (v20/v21) from archived result tables.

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
OUT = os.path.join(BASE, r'08_manuscript\v20_high_density\figures_main')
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
    (2.75, 'Single-cell', 'HSIL | CSCC | ADC\nmacrophage perturbation'),
    (5.35, 'Spatial', 'GSE208654 (4 stages)\nindependent Stereo-seq'),
    (7.95, 'Orthogonal', 'TCGA | HPA | Hi-C\nDepMap | docking/MD'),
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
ax.set_ylim(-8.85, 0.85)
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

# =====================================================================
# Figure 2. TCGA multi-omics, pathways and survival
# =====================================================================
fig = plt.figure(figsize=(7.2, 7.9))
gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.30, 0.78], width_ratios=[1.0, 1.0],
                      hspace=0.36, wspace=0.68, left=0.145, right=0.975, top=0.950, bottom=0.070)

# A multi-omics attribution heatmap
ax = fig.add_subplot(gs[0, 0])
features = ['CNV', 'Methylation', 'miR-34a', 'miR-200a', 'Macrophage', 'CAF', 'T cell', 'Cytotoxic', 'Endothelial']
vals = {
    'ITGB1': [0.315, -0.231, -0.344, -0.138, 0.333, 0.488, 0.259, 0.250, 0.267],
    'ARPC1B': [0.513, -0.169, np.nan, np.nan, 0.329, 0.203, 0.305, 0.304, 0.281],
    'ACTR2': [-0.014, -0.014, np.nan, np.nan, 0.228, 0.013, 0.235, 0.245, 0.351],
}
mat = np.array([vals[g] for g in GENES]).T
masked = np.ma.masked_invalid(mat)
cmap = plt.cm.RdBu_r.copy(); cmap.set_bad('#F2F2F2')
im = ax.imshow(masked, cmap=cmap, vmin=-0.55, vmax=0.55, aspect='auto')
ax.set_xticks(range(len(GENES))); ax.set_xticklabels(GENES, fontsize=6.4)
ax.set_yticks(range(len(features))); ax.set_yticklabels(features, fontsize=5.8)
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        if np.isnan(mat[i, j]):
            ax.text(j, i, '—', ha='center', va='center', fontsize=5.3, color='#888888')
        else:
            ax.text(j, i, f'{mat[i, j]:.2f}', ha='center', va='center', fontsize=5.1,
                    color='white' if abs(mat[i, j]) > 0.40 else 'black')
cbar_right(fig, im, ax, size=0.042, pad=0.03, label='Spearman rho', tick=5.2)
for s in ax.spines.values():
    s.set_visible(False)
tag(fig, ax, 'A')

# B variance explained
ax = fig.add_subplot(gs[0, 1])
var = pd.DataFrame({'gene': GENES, 'pct': [6.1, 2.0, 2.3]})
bars = ax.bar(var['gene'], var['pct'], color=[GENE_COL[g] for g in GENES], width=0.58)
for b, v in zip(bars, var['pct']):
    ax.text(b.get_x() + b.get_width() / 2, v + 0.15, f'{v:.1f}%', ha='center', fontsize=5.8)
ax.set_ylabel('Residual partial R$^2$ (%)', labelpad=2)
ax.set_ylim(0, 7.3)
clean_ax(ax)
tag(fig, ax, 'B', x=0.530)

# C pathway correlations
ax = fig.add_subplot(gs[1, 0])
pw = pd.read_csv(os.path.join(BASE, r'optimization_v4\02_pathway_tf\tables\table_pathway_target_cor_by_histology.csv'))
pw = pw[pw['histology'] == 'SCC']
sel_pw = ['HALLMARK_TGF_BETA_SIGNALING', 'KEGG_FOCAL_ADHESION', 'KEGG_ECM_RECEPTOR_INTERACTION',
          'PID_INTEGRIN1_PATHWAY', 'HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION',
          'KEGG_REGULATION_OF_ACTIN_CYTOSKELETON', 'HALLMARK_IL6_JAK_STAT3_SIGNALING',
          'HALLMARK_INTERFERON_GAMMA_RESPONSE', 'MP110_macropinocytosis', 'HALLMARK_HYPOXIA']
short = ['TGF-beta', 'Focal adhesion', 'ECM-receptor', 'Integrin1', 'EMT', 'Actin cytoskeleton',
         'IL6-JAK-STAT3', 'IFN-gamma', 'Macropinocytosis', 'Hypoxia']
sub = pw[pw['pathway'].isin(sel_pw)]
piv = sub.pivot_table(index='pathway', columns='target', values='rho').reindex(index=sel_pw, columns=GENES)
for i, path in enumerate(sel_pw):
    for j, g in enumerate(GENES):
        v = piv.loc[path, g]
        if pd.notna(v):
            ax.scatter(j, i, s=10 + abs(v) * 90, c=v, cmap='RdBu_r', vmin=-0.6, vmax=0.7, edgecolor='none')
ax.set_xlim(-0.55, 2.55); ax.set_ylim(len(sel_pw) - 0.5, -0.5)
ax.set_xticks(range(3)); ax.set_xticklabels(GENES, fontsize=6.4)
ax.set_yticks(range(len(short))); ax.set_yticklabels(short, fontsize=5.7)
ax.axvline(0.5, color='#D0D0D0', lw=0.5); ax.axvline(1.5, color='#D0D0D0', lw=0.5)
clean_ax(ax, left=False, bottom=False)
ax.tick_params(axis='y', length=0); ax.tick_params(axis='x', length=0)
tag(fig, ax, 'C')

# D survival forest
ax = fig.add_subplot(gs[1, 1])
surv = pd.read_csv(os.path.join(BASE, r'optimization_v8_public_validation\results\survival_robustness\table_survival_robustness_v8.csv'))
mv = pd.read_csv(os.path.join(BASE, r'optimization_v2\03_tcga_multivariable\tables\tcga_multivariable_cox_summary.csv'))
rows = []
r = mv[(mv['subtype'] == 'SCC') & (mv['target'] == 'ITGB1') & (mv['endpoint'] == 'OS') & (mv['score'] == 'target_expr')].iloc[0]
rows.append(('TCGA-CSCC OS', 'ITGB1', r['HR_uni'], r['CI_low_uni'], r['CI_high_uni'], 'cohort'))
rows.append(('TCGA-CSCC OS (adj.)', 'ITGB1', r['HR_adj'], r['CI_low_adj'], r['CI_high_adj'], 'cohort'))
for adj, lab in [('CAF', '+ CAF'), ('Macrophage', '+ Macrophage'), ('Cytotoxic', '+ Cytotoxic'),
                 ('Tcell', '+ T cell'), ('CAF_Macro_Cyto', '+ CAF/Macro/Cyto')]:
    rr = surv[surv['analysis'] == f'OS Cox CSCC ITGB1, TME adjustment: {adj}'].iloc[0]
    rows.append((lab, 'ITGB1', rr['estimate'], rr['lower'], rr['upper'], 'tme'))
fg = surv[surv['analysis'] == 'Fine-Gray DSS, CSCC ITGB1'].iloc[0]
rows.append(('TCGA-CSCC DSS (Fine-Gray)', 'ITGB1', fg['estimate'], fg['lower'], fg['upper'], 'cohort'))
adc = surv[surv['analysis'] == 'Fine-Gray DSS, ADC ARPC1B (age_stage)'].iloc[0]
rows.append(('TCGA-ADC DSS (age/stage)', 'ARPC1B', adc['estimate'], adc['lower'], adc['upper'], 'cohort'))
for i, (lab, g, est, lo, hi, typ) in enumerate(rows):
    col = GENE_COL[g]
    ax.plot([lo, hi], [i, i], color=col, lw=1.0)
    ax.plot(est, i, 'o', ms=4.0, color=col)
ax.axvline(1, color='#8A8A8A', lw=0.6, ls='--')
ax.set_xscale('log'); ax.set_xlim(0.9, 14.5)
ax.set_xticks([1, 2, 4, 8]); ax.set_xticklabels(['1', '2', '4', '8'], fontsize=5.6)
ax.xaxis.set_minor_locator(NullLocator()); ax.tick_params(axis='x', which='major', pad=2)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows], fontsize=5.5)
ax.invert_yaxis()
ax.set_xlabel('Hazard ratio (95% CI)', labelpad=2)
clean_ax(ax)
tag(fig, ax, 'D', x=0.530)

# E: TCGA-CESC bulk marker-score correlations
ax = fig.add_subplot(gs[2, :])
bulk = pd.read_csv(os.path.join(BASE, r'optimization_v8_public_validation\results\bulk_deconv\tables\TCGA_CESC_bulk_marker_candidate_correlations.csv'))
bulk = bulk[bulk['histology'] == 'SCC']
comps = ['Epithelial', 'Fibroblast', 'Endothelial', 'Macrophage', 'T cell', 'Neutrophil', 'B/Plasma', 'SMC', 'Mast']
xbase = np.arange(len(comps)); width = 0.25
for j, g in enumerate(GENES):
    d = bulk[bulk['feature'] == g].set_index('compartment').reindex(comps)
    vals = d['spearman_rho'].values; fdr = d['fdr'].values
    bars = ax.bar(xbase + (j - 1) * width, vals, width=width, color=GENE_COL[g], label=g, alpha=0.95, linewidth=0)
    for b, q in zip(bars, fdr):
        if pd.notna(q) and q < 0.05:
            b.set_hatch('///')
ax.axhline(0, color='#777777', lw=0.5)
ax.set_xticks(xbase); ax.set_xticklabels(comps, rotation=28, ha='right', fontsize=5.4)
ax.set_ylabel('Spearman rho with\nmarker score (SCC)', fontsize=5.8, labelpad=2)
ax.set_ylim(-0.2, 0.42)
ax.legend(loc='upper left', ncol=3, fontsize=5.4, handlelength=1.0, columnspacing=0.8, borderaxespad=0.2)
clean_ax(ax)
tag(fig, ax, 'E')
save(fig, 'Fig2_TCGA_multiomics_survival')

# =====================================================================
# Figure 3. Single-cell localisation, perturbation and upstream context
# =====================================================================
fig = plt.figure(figsize=(7.2, 8.1))
gs = fig.add_gridspec(3, 2, height_ratios=[1.00, 1.32, 0.70], width_ratios=[1.12, 1.0],
                      hspace=0.36, wspace=0.74, left=0.130, right=0.975, top=0.950, bottom=0.060)

# A HSIL candidate expression dot plot
ax = fig.add_subplot(gs[0, 0])
hs = pd.read_csv(os.path.join(BASE, r'optimization_v8_public_validation\results\spatial_deconv\HSIL_candidate_by_celltype.csv'))
hs = hs[hs['Sample'] == 'HSIL']
ct_order = hs.groupby('cellType')['mean_expr'].mean().sort_values(ascending=False).index.tolist()
if 'macrophages' in ct_order:
    ct_order.remove('macrophages'); ct_order.insert(0, 'macrophages')
if 'DC' in ct_order:
    ct_order.remove('DC'); ct_order.insert(1, 'DC')
hs['cellType'] = pd.Categorical(hs['cellType'], categories=ct_order, ordered=True)
for i, g in enumerate(GENES):
    d = hs[hs['gene'] == g]
    ax.scatter([ct_order.index(c) for c in d['cellType']], [i] * len(d),
               s=d['pct_expressing'] * 95 + 4, c=d['mean_expr'], cmap='YlGnBu',
               vmin=0.2, vmax=2.0, edgecolor='#4D4D4D', linewidth=0.3)
ax.set_yticks(range(3)); ax.set_yticklabels(GENES, fontsize=6.6)
ax.set_xticks(range(len(ct_order))); ax.set_xticklabels(ct_order, rotation=38, ha='right', fontsize=5.7)
ax.set_ylim(-0.6, 2.6); ax.set_xlim(-0.6, len(ct_order) - 0.4)
clean_ax(ax)
sm = plt.cm.ScalarMappable(cmap='YlGnBu', norm=plt.Normalize(0.2, 2.0)); sm.set_array([])
cbar_right(fig, sm, ax, size=0.042, pad=0.03, label='Mean expression', tick=5.2)
tag(fig, ax, 'A')

# B virtual perturbation
ax = fig.add_subplot(gs[0, 1])
pert = pd.DataFrame({
    'label': ['ITGB1 KO', 'ITGB1 OE', 'ARPC1B KO', 'ARPC1B OE', 'ACTR2 KO', 'ACTR2 OE'],
    'n': [137, 137, 56, 54, 57, 55],
    'Z': [5.32, 5.07, 4.87, 4.49, 4.88, 4.48],
    'col': [C['itg']] * 2 + [C['arpc']] * 2 + [C['actr']] * 2,
})
x = np.arange(len(pert))
ax.bar(x, pert['n'], color=pert['col'], width=0.58, alpha=0.88)
ax.set_ylabel('Significant genes (n)', labelpad=2)
ax.set_ylim(0, 170)
ax.set_xticks(x); ax.set_xticklabels(pert['label'], rotation=35, ha='right', fontsize=5.7)
ax2 = ax.twinx()
ax2.plot(x, pert['Z'], 'o-', color='#222222', lw=0.7, ms=3.0)
ax2.set_ylim(3.6, 6.3); ax2.set_ylabel('Perturbation Z', fontsize=5.8, labelpad=2)
ax2.tick_params(labelsize=5.6)
clean_ax(ax); ax2.spines['top'].set_visible(False)
tag(fig, ax, 'B', x=ax.get_position().x0 - 0.078)

# C upstream TFs (three stacked subpanels)
ax_cbg = fig.add_subplot(gs[1, 0]); ax_cbg.axis('off')
sub_gs = gs[1, 0].subgridspec(3, 1, hspace=0.68)
tf_files = [('ITGB1', r'scTAM_SCC_TF_ITGB1_cor.csv', C['itg']),
            ('ARPC1B', r'scTAM_ADC_TF_ARPC1B_cor.csv', C['arpc']),
            ('ACTR2', r'scTAM_ADC_TF_ACTR2_cor.csv', C['actr'])]
for k, (g, fn, col) in enumerate(tf_files):
    axt = fig.add_subplot(sub_gs[k])
    d = pd.read_csv(os.path.join(BASE, r'03_upstream_regulation\results', fn))
    d['abs'] = d['spearman_rho'].abs()
    top = d.sort_values('abs', ascending=False).head(4).iloc[::-1]
    axt.barh(range(len(top)), top['spearman_rho'], color=col, height=0.62, alpha=0.88)
    axt.set_yticks(range(len(top))); axt.set_yticklabels(top['tf'], fontsize=5.4)
    axt.axvline(0, color='#666666', lw=0.5)
    axt.set_xlim(-0.7, 0.75)
    axt.set_title(g, fontsize=6.2, fontweight='bold', loc='left', pad=1.2)
    axt.tick_params(axis='x', labelsize=5.0, pad=1)
    axt.set_xticks([-0.5, 0.0, 0.5])
    clean_ax(axt)
    if k == 0:
        axt.set_ylabel('rho', fontsize=5.2, labelpad=1)
tag(fig, ax_cbg, 'C')

# D ligand activity
ax = fig.add_subplot(gs[1, 1])
lig = pd.DataFrame({
    'label': ['SCC\nITGB1', 'ADC\nARPC1B', 'ADC\nACTR2'],
    'val': [0.2986, 0.2192, 0.2084],
    'lig': ['CSF1', 'ANGPTL4', 'ANGPTL4'],
    'col': [C['itg'], C['arpc'], C['actr']],
})
ax.bar(range(3), lig['val'], color=lig['col'], width=0.55)
for i, (v, l) in enumerate(zip(lig['val'], lig['lig'])):
    ax.text(i, v + 0.006, f'{l}\n{v:.3f}', ha='center', va='bottom', fontsize=5.5)
ax.set_xticks(range(3)); ax.set_xticklabels(lig['label'], fontsize=5.7)
ax.set_ylabel('Ligand activity (NicheNet)', labelpad=2)
ax.set_ylim(0, 0.39)
clean_ax(ax)
tag(fig, ax, 'D', x=ax.get_position().x0 - 0.078)

# E: HVG sensitivity of virtual perturbation
ax = fig.add_subplot(gs[2, :])
sens_files = {
    ('SCC', 'main5000'): r'02_virtual_perturbation\results\SCC_main5000_perturbation_summary.csv',
    ('SCC', 'sens3000'): r'02_virtual_perturbation\results\SCC_sens3000_perturbation_summary.csv',
    ('ADC', 'main5000'): r'02_virtual_perturbation\results\ADC_main5000_perturbation_summary.csv',
    ('ADC', 'sens3000'): r'02_virtual_perturbation\results\ADC_sens3000_perturbation_summary.csv',
}
pert_parts = []
for (sub, net), rel in sens_files.items():
    d = pd.read_csv(os.path.join(BASE, rel)); d['net'] = net; pert_parts.append(d)
pert_all = pd.concat(pert_parts, ignore_index=True)
groups = [('ITGB1', 'KO'), ('ITGB1', 'OE'), ('ARPC1B', 'KO'), ('ARPC1B', 'OE')]
labels = [f'{g}\n{m}' for g, m in groups]
x = np.arange(len(groups)); w = 0.34
for k, (net, col, lab) in enumerate([('main5000', '#5B7C99', '5,335 genes'), ('sens3000', '#C45A3C', '3,000 genes')]):
    vals = []
    for g, m in groups:
        d = pert_all[(pert_all['net'] == net) & (pert_all['gene'] == g) & (pert_all['mode'] == m)]
        vals.append(int(d['n_sig_padj05_excluding_target'].iloc[0]) if len(d) else np.nan)
    bars = ax.bar(x + (k - 0.5) * w, vals, width=w, color=col, label=lab, alpha=0.9)
    for b, v in zip(bars, vals):
        if pd.notna(v):
            ax.text(b.get_x() + b.get_width() / 2, v + 2.5, f'{int(v)}', ha='center', fontsize=5.3)
ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=5.8)
ax.set_ylabel('Significant genes (n)', labelpad=2)
ax.set_ylim(0, 160)
ax.legend(loc='upper right', fontsize=5.4, ncol=2, handlelength=1.1, borderaxespad=0.3)
clean_ax(ax)
tag(fig, ax, 'E')
save(fig, 'Fig3_single_cell_perturbation')

# =====================================================================
# Figure 4. Protein and external validation
# =====================================================================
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
    if c not in counts.columns: counts[c] = 0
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

# D GSE44001 external DFS forest
ax = fig.add_subplot(gs[1, 1])
gse = surv[surv['analysis'].str.startswith('External GSE44001 DFS')].copy()
gse['short'] = gse['analysis'].str.replace('External GSE44001 DFS, ', '', regex=False)
gse['short'] = gse['short'].str.replace(' univariable', ' (uni)').str.replace(' adjusted', ' (adj)')
gse['gene'] = gse['term'].str.replace('_z', '', regex=False)
for i, (_, r) in enumerate(gse.iterrows()):
    col = GENE_COL[r['gene']]
    ax.plot([r['lower'], r['upper']], [i, i], color=col, lw=1.0)
    ax.plot(r['estimate'], i, 'o', ms=4.0, color=col)
ax.axvline(1, color='#8A8A8A', lw=0.6, ls='--')
ax.set_xscale('log'); ax.set_xlim(0.55, 2.4)
ax.set_xticks([0.6, 0.8, 1.0, 1.5, 2.0])
ax.set_xticklabels(['0.6', '0.8', '1.0', '1.5', '2.0'], fontsize=5.6)
ax.xaxis.set_minor_locator(NullLocator()); ax.tick_params(axis='x', which='major', pad=2)
ax.set_yticks(range(len(gse))); ax.set_yticklabels(gse['short'], fontsize=5.4)
ax.invert_yaxis()
ax.set_xlabel('DFS hazard ratio (95% CI)', labelpad=2)
clean_ax(ax)
tag(fig, ax, 'D', x=0.525)
save(fig, 'Fig4_protein_external_validation')

# =====================================================================
# Figure 5. Spatial transcriptomics
# =====================================================================
sp = pd.read_csv(os.path.join(BASE, r'optimization_v8_public_validation\results\spatial_state_validation\spatial_state_scores_v17.csv.gz'),
                 usecols=['stage', 'array_row', 'array_col', 'MPscore_z', 'ITGB1_z', 'ARPC1B_z', 'ACTR2_z',
                          'prop_B/Plasma', 'prop_Endothelial', 'prop_Fibroblast', 'prop_Macrophage',
                          'prop_Mast', 'prop_Neutrophil', 'prop_SMC', 'prop_T cell', 'prop_Epithelial'])
fig = plt.figure(figsize=(7.2, 9.4))
outer = fig.add_gridspec(4, 1, height_ratios=[1.45, 0.92, 1.08, 1.02], hspace=0.48,
                         left=0.125, right=0.975, top=0.950, bottom=0.060)

# A spatial maps: 2 x 4 small axes + dedicated colorbar row
top = outer[0].subgridspec(3, 4, height_ratios=[1, 1, 0.045], wspace=0.06, hspace=0.08)
stages = ['Normal', 'HSIL', 'CSCC', 'ADC']
feat_names = [('MPscore_z', 'MPscore'), ('ARPC1B_z', 'ARPC1B')]
map_axes = []
for rr, (feat, flab) in enumerate(feat_names):
    for cc, st in enumerate(stages):
        axm = fig.add_subplot(top[rr, cc])
        d = sp[sp['stage'] == st]
        axm.scatter(d['array_col'], -d['array_row'], c=d[feat].clip(-2, 2), s=1.4,
                    cmap='RdBu_r', vmin=-2, vmax=2, linewidths=0, rasterized=True)
        axm.set_xticks([]); axm.set_yticks([])
        for s in axm.spines.values(): s.set_visible(False)
        axm.set_aspect('equal')
        if rr == 0: axm.set_title(st, fontsize=6.2, pad=1.5)
        if cc == 0: axm.set_ylabel(flab, fontsize=6.2, labelpad=2)
        map_axes.append(axm)
sm = plt.cm.ScalarMappable(cmap='RdBu_r', norm=TwoSlopeNorm(vmin=-2, vcenter=0, vmax=2)); sm.set_array([])
cax = fig.add_subplot(top[2, 1:3])
cb = fig.colorbar(sm, cax=cax, orientation='horizontal')
cb.set_label('Spot z-score', fontsize=5.8, labelpad=1.5)
cb.ax.tick_params(labelsize=5.2, length=2, width=0.4)
tag(fig, map_axes[0], 'A')

# B deconvolution composition
ax = fig.add_subplot(outer[1])
props = ['prop_B/Plasma', 'prop_Endothelial', 'prop_Fibroblast', 'prop_Macrophage',
         'prop_Mast', 'prop_Neutrophil', 'prop_SMC', 'prop_T cell', 'prop_Epithelial']
comp_names = ['B/Plasma', 'Endothelial', 'Fibroblast', 'Macrophage', 'Mast', 'Neutrophil', 'SMC', 'T cell', 'Epithelial']
stage_means = sp.groupby('stage')[props].mean().reindex(stages)
stage_means = stage_means.div(stage_means.sum(axis=1), axis=0) * 100
col_pal = ['#B5C7D3', '#7FA9C4', '#D8A47F', '#B55D4C', '#C7B8D9', '#E3C567', '#8FA98F', '#6B8E8E', '#4A6C7A']
bottom = np.zeros(len(stages))
for c, name, col in zip(props, comp_names, col_pal):
    vals = stage_means[c].values
    ax.bar(range(len(stages)), vals, bottom=bottom, color=col, width=0.54, label=name)
    bottom += vals
ax.set_xticks(range(len(stages))); ax.set_xticklabels(stages, fontsize=6.4)
ax.set_ylabel('Mean spot fraction (%)', labelpad=2); ax.set_ylim(0, 100)
ax.legend(ncol=5, loc='lower left', bbox_to_anchor=(0.0, 1.015), fontsize=5.1,
          handlelength=0.8, handletextpad=0.3, columnspacing=0.8, labelspacing=0.3)
clean_ax(ax)
tag(fig, ax, 'B')

# C independent section, compact paired boxes
ax = fig.add_subplot(outer[2])
ind = pd.read_csv(os.path.join(BASE, r'optimization_v8_public_validation\results\spatial_independent_validation\ind_spatial_spot_level.csv.gz'),
                  usecols=['SpotType', 'MPscore_z', 'ITGB1_z', 'ARPC1B_z', 'ACTR2_z'])
present = [x for x in ['Normal', 'Malignant'] if x in ind['SpotType'].unique()]
features2 = [('MPscore_z', 'MPscore'), ('ITGB1_z', 'ITGB1'), ('ARPC1B_z', 'ARPC1B'), ('ACTR2_z', 'ACTR2')]
for j, (feat, flab) in enumerate(features2):
    for k, st in enumerate(present):
        vals = ind.loc[ind['SpotType'] == st, feat].dropna().values
        pos = j + (k - 0.5) * 0.34
        bp = ax.boxplot([vals], positions=[pos], widths=0.28, patch_artist=True, showfliers=False,
                        medianprops=dict(color='#222222', lw=0.8),
                        whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6), boxprops=dict(lw=0.5))
        bp['boxes'][0].set_facecolor('#B8C4CE' if k == 0 else '#D98C6E')
        bp['boxes'][0].set_alpha(0.9)
ax.set_xlim(-0.5, len(features2) - 0.5)
ax.set_xticks(range(len(features2)))
ax.set_xticklabels([f[1] for f in features2], fontsize=6.4)
ax.set_ylabel('Spot z-score', labelpad=2)
ax.axhline(0, color='#999999', lw=0.5, ls='--')
handles = [Rectangle((0, 0), 1, 1, color='#B8C4CE'), Rectangle((0, 0), 1, 1, color='#D98C6E')]
ax.legend(handles, present, loc='upper right', ncol=2, fontsize=5.4, borderaxespad=0.2)
clean_ax(ax)
tag(fig, ax, 'C')

# D marker module correlations + E matched controls (E labels on the right to avoid overlap)
ax_row = fig.add_subplot(outer[3]); ax_row.axis('off')
rp = ax_row.get_position()
ax = fig.add_axes([0.125, rp.y0, 0.190, rp.height])
mm = pd.read_csv(os.path.join(BASE, r'optimization_v8_public_validation\results\spatial_independent_validation\ind_marker_module_correlations.csv'))
mm = mm[mm['scope'] == 'all_spots']
mods = ['Macrophage', 'DC', 'CAF', 'Epithelial', 'T cell', 'Endothelial']
piv = mm.pivot_table(index='module', columns='feature', values='spearman_rho').reindex(index=mods, columns=GENES)
im = ax.imshow(piv.values, cmap='RdBu_r', vmin=-0.05, vmax=0.25, aspect='auto')
ax.set_xticks(range(3)); ax.set_xticklabels(GENES, fontsize=6.0)
ax.set_yticks(range(len(mods))); ax.set_yticklabels(mods, fontsize=5.6)
for i in range(piv.shape[0]):
    for j in range(piv.shape[1]):
        v = piv.values[i, j]
        ax.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=4.7,
                color='white' if abs(v) > 0.18 else 'black')
for s in ax.spines.values(): s.set_visible(False)
cax = fig.add_axes([0.321, rp.y0, 0.012, rp.height])
cb = fig.colorbar(im, cax=cax)
cb.set_label('Spearman rho', fontsize=5.4, labelpad=1.2)
cb.ax.tick_params(labelsize=5.0, length=2, width=0.4)
tag(fig, ax, 'D')

ax = fig.add_axes([0.505, rp.y0, 0.285, rp.height])
mc = pd.read_csv(os.path.join(BASE, r'optimization_v8_public_validation\results\spatial_independent_validation\ind_marker_module_matched_controls.csv'))
mc = mc[mc['module'].isin(['Macrophage', 'DC', 'CAF', 'Epithelial'])].copy()
mc['lab'] = mc['candidate'] + '–' + mc['module'].replace({'Macrophage': 'Mac', 'Epithelial': 'Epi'})
ypos = np.arange(len(mc))
cols = mc['candidate'].map(GENE_COL)
ax.axvline(0, color='#777777', lw=0.5, ls='--')
for i, (_, r) in enumerate(mc.iterrows()):
    ax.plot([r['control_q025'], r['control_q975']], [i, i], color='#B5B5B5', lw=1.0)
    ax.plot(r['observed_diff'], i, 'o', ms=3.6, color=cols.iloc[i])
ax.set_yticks(ypos); ax.set_yticklabels(mc['lab'], fontsize=5.1)
ax.yaxis.tick_right()
ax.tick_params(axis='y', pad=2, length=2)
ax.invert_yaxis()
ax.set_xlabel('Observed minus matched-control mean', labelpad=2)
clean_ax(ax)
tag(fig, ax, 'E', x=0.445)
save(fig, 'Fig5_spatial_transcriptomics')

# =====================================================================
# Figure 6. Independent CSCC Stereo-seq validation (rebuilt in Python for exact alignment)
# =====================================================================
IND = os.path.join(BASE, r'optimization_v8_public_validation\results\spatial_independent_validation')
fig = plt.figure(figsize=(7.2, 6.8))

# A: three spatial maps with identical axes boxes (same x/y limits and aspect)
spots = pd.read_csv(os.path.join(IND, 'ind_spatial_spot_level.csv.gz'))
uniq = np.sort(np.unique(spots['ITGB1_z'].dropna().values))
cut_itg = uniq[np.argmax(np.diff(uniq)) + 1]
detected = spots['ITGB1_z'].values >= cut_itg
xlim = (spots['x'].min() - 120, spots['x'].max() + 120)
ylim = (spots['y'].min() - 120, spots['y'].max() + 120)
map_pos = [[0.040, 0.600, 0.188, 0.335], [0.238, 0.600, 0.188, 0.335], [0.436, 0.600, 0.188, 0.335]]
map_axes = []
for j, box in enumerate(map_pos):
    axm = fig.add_axes(box)
    if j == 0:
        axm.scatter(spots.loc[~detected, 'x'], spots.loc[~detected, 'y'], s=0.8, c='#C6C6C6',
                    linewidths=0, rasterized=True)
        axm.scatter(spots.loc[detected, 'x'], spots.loc[detected, 'y'], s=0.8, c='#D55E00',
                    linewidths=0, rasterized=True)
        axm.scatter([], [], s=10, c='#C6C6C6', label='Undetected')
        axm.scatter([], [], s=10, c='#D55E00', label='Detected')
        axm.legend(loc='upper left', bbox_to_anchor=(-0.02, -0.015), ncol=2, fontsize=5.1,
                   handletextpad=0.15, columnspacing=0.45, borderaxespad=0.0)
        axm.set_title('ITGB1', fontsize=7.0, fontweight='bold', pad=3)
    else:
        feat = 'ARPC1B_z' if j == 1 else 'MPscore_z'
        vals = np.clip(spots[feat].values, -2, 2.5)
        sc = axm.scatter(spots['x'], spots['y'], c=vals, s=0.8, cmap='RdBu_r',
                         norm=TwoSlopeNorm(vmin=-2, vcenter=0, vmax=2.5), linewidths=0, rasterized=True)
        axm.set_title('ARPC1B' if j == 1 else 'MPscore', fontsize=7.0, fontweight='bold', pad=3)
        caxm = axm.inset_axes([0.12, -0.060, 0.76, 0.018])
        cbm = fig.colorbar(sc, cax=caxm, orientation='horizontal')
        cbm.set_ticks([-2, 0, 2]); cbm.ax.tick_params(labelsize=4.9, length=1.5, width=0.35, pad=1)
        cbm.outline.set_linewidth(0.4)
    axm.set_xlim(xlim); axm.set_ylim(ylim)
    axm.set_aspect('equal', adjustable='box')
    axm.set_xticks([]); axm.set_yticks([])
    for s in axm.spines.values(): s.set_visible(False)
    map_axes.append(axm)
tag(fig, map_axes[0], 'A')

# B: mean NNLS compartment fractions
ax = fig.add_axes([0.775, 0.600, 0.185, 0.320])
mp = pd.read_csv(os.path.join(IND, 'ind_mean_proportions.csv'), header=None, skiprows=1,
                 names=['compartment', 'mean_prop'])
mp['compartment'] = mp['compartment'].str.replace('prop_', '', regex=False)
mp = mp.sort_values('mean_prop', ascending=True).reset_index(drop=True)
yy = np.arange(len(mp))
ax.barh(yy, mp['mean_prop'], height=0.64, color='#0072B2', edgecolor='black', linewidth=0.25)
for yv, v in zip(yy, mp['mean_prop']):
    ax.text(v + 0.012, yv, f'{v:.3f}', va='center', ha='left', fontsize=5.1)
ax.set_yticks(yy); ax.set_yticklabels(mp['compartment'], fontsize=5.8)
ax.set_xlim(0, 0.78)
ax.set_xlabel('Mean estimated fraction', fontsize=5.8, labelpad=2)
clean_ax(ax)
tag(fig, ax, 'B', x=0.705)


def star(q):
    if pd.isna(q): return ''
    return '***' if q < 0.001 else ('**' if q < 0.01 else ('*' if q < 0.05 else ''))


# C: independent-section neighbourhood heatmap (same-reference NNLS)
ax = fig.add_axes([0.088, 0.205, 0.185, 0.275])
niche = pd.read_csv(os.path.join(IND, 'ind_spatial_niche_neighborhood.csv'))
cand_order = ['MPscore', 'ACTR2', 'ARPC1B', 'ITGB1']
nb_order = ['Fibroblast', 'Macrophage', 'Epithelial']
nc = niche[niche['candidate'].isin(cand_order) & niche['neighbor_type'].isin(nb_order)].copy()
matc = nc.pivot_table(index='candidate', columns='neighbor_type', values='diff').reindex(index=cand_order, columns=nb_order)
qmat = nc.pivot_table(index='candidate', columns='neighbor_type', values='bh_q_all').reindex(index=cand_order, columns=nb_order)
limc = np.nanmax(np.abs(matc.values))
im = ax.imshow(matc.values, cmap='RdBu_r', vmin=-limc, vmax=limc, aspect='auto')
for i in range(len(cand_order)):
    for j in range(len(nb_order)):
        v = matc.values[i, j]
        ax.text(j, i, f'{v:+.3f}{star(qmat.values[i, j])}', ha='center', va='center', fontsize=5.4)
ax.set_xticks(range(len(nb_order))); ax.set_xticklabels(nb_order, rotation=25, ha='right', fontsize=5.8)
ax.set_yticks(range(len(cand_order))); ax.set_yticklabels(cand_order, fontsize=5.8)
for s in ax.spines.values(): s.set_visible(False)
cax = fig.add_axes([0.277, 0.275, 0.008, 0.130])
cb = fig.colorbar(im, cax=cax)
cb.ax.tick_params(labelsize=4.8, length=1.8, width=0.35)
tag(fig, ax, 'C')

# D: matched-control negative controls, grouped by candidate
ax = fig.add_axes([0.408, 0.205, 0.242, 0.265])
mc = pd.read_csv(os.path.join(IND, 'ind_niche_matched_controls_summary.csv'))
mc = mc[mc['candidate'].isin(GENES) & mc['neighbor_type'].isin(nb_order)].copy()
mc['candidate'] = pd.Categorical(mc['candidate'], categories=GENES, ordered=True)
mc['neighbor_type'] = pd.Categorical(mc['neighbor_type'], categories=nb_order, ordered=True)
mc = mc.sort_values(['candidate', 'neighbor_type']).reset_index(drop=True)
offs = {'Fibroblast': -0.27, 'Macrophage': 0.0, 'Epithelial': 0.27}
xs = []
for i, r in mc.iterrows():
    gi = GENES.index(r['candidate'])
    xv = gi + offs[r['neighbor_type']]
    xs.append(xv)
    ax.plot([xv, xv], [r['control_q025'], r['control_q975']], color='#777777', lw=0.85, zorder=1)
    mk = '^' if r['empirical_p_two_sided'] < 0.05 else 'o'
    ax.scatter(xv, r['observed_diff'], marker=mk, s=16, color=GENE_COL[r['candidate']], zorder=3, linewidths=0)
ax.axhline(0, color='#777777', lw=0.5, ls='--', zorder=0)
ax.set_xticks(xs); ax.set_xticklabels([r['neighbor_type'][:2] if r['neighbor_type'] != 'Macrophage' else 'Ma' for _, r in mc.iterrows()], fontsize=5.1)
# Fi / Ma / Ep labels
ax.set_xticklabels(['Fi', 'Ma', 'Ep'] * 3, fontsize=5.1)
ymax = ax.get_ylim()[1]
for gi, g in enumerate(GENES):
    ax.text(gi, ymax * 1.03, g, ha='center', va='bottom', fontsize=6.2, fontweight='bold')
ax.set_xlim(-0.55, 2.55)
ax.set_ylabel('Neighbourhood difference', fontsize=5.8, labelpad=2)
clean_ax(ax)
handles = [Line2D([0], [0], marker='o', color='none', markerfacecolor='#555555', markersize=4, linestyle='none'),
           Line2D([0], [0], marker='^', color='none', markerfacecolor='#555555', markersize=4, linestyle='none')]
ax.legend(handles, ['NS', 'P<0.05 (nominal)'], loc='upper center', bbox_to_anchor=(0.5, -0.22),
          ncol=2, fontsize=5.2, handletextpad=0.25, columnspacing=0.9, borderaxespad=0.0)
tag(fig, ax, 'D', x=0.374)

# E: orthogonal author SpotMap neighbourhood heatmap
ax = fig.add_axes([0.725, 0.205, 0.170, 0.275])
sm = pd.read_csv(os.path.join(IND, 'ind_spotmap_niche.csv'))
nbe = ['Fibroblast', 'Macrophage', 'Squamous']
sme = sm[sm['candidate'].isin(cand_order) & sm['neighbor_label'].isin(nbe)].copy()
mate = sme.pivot_table(index='candidate', columns='neighbor_label', values='diff').reindex(index=cand_order, columns=nbe)
qmate = sme.pivot_table(index='candidate', columns='neighbor_label', values='bh_q_all').reindex(index=cand_order, columns=nbe)
lime = np.nanmax(np.abs(mate.values))
im = ax.imshow(mate.values, cmap='RdBu_r', vmin=-lime, vmax=lime, aspect='auto')
for i in range(len(cand_order)):
    for j in range(len(nbe)):
        v = mate.values[i, j]
        ax.text(j, i, f'{v:+.3f}{star(qmate.values[i, j])}', ha='center', va='center', fontsize=5.4)
ax.set_xticks(range(len(nbe))); ax.set_xticklabels(nbe, rotation=25, ha='right', fontsize=5.8)
ax.set_yticks(range(len(cand_order))); ax.set_yticklabels(cand_order, fontsize=5.8)
for s in ax.spines.values(): s.set_visible(False)
cax = fig.add_axes([0.899, 0.275, 0.008, 0.130])
cb = fig.colorbar(im, cax=cax)
cb.ax.tick_params(labelsize=4.8, length=1.8, width=0.35)
tag(fig, ax, 'E', x=0.668)
save(fig, 'Fig6_independent_spatial_validation')

# =====================================================================
# Figure 7 (v20 numbering). DLO Hi-C, docking/MD and dependency
# =====================================================================
fig = plt.figure(figsize=(7.2, 7.6))
outer = fig.add_gridspec(3, 1, height_ratios=[1.0, 1.0, 0.85], hspace=0.50,
                         left=0.130, right=0.975, top=0.950, bottom=0.070)
top = outer[0].subgridspec(1, 2, wspace=0.36)
mid = outer[1].subgridspec(1, 2, wspace=0.58)

# A compartment PC1 scatter
ax = fig.add_subplot(top[0])
comp = pd.read_csv(os.path.join(BASE, r'optimization_v5_hic\02_compartment\compartment_bins_1Mb_wide_common.csv'))
ax.scatter(comp['Ncepi'], comp['Carcinoma_1'], s=2.2, c='#3D6B8A', alpha=0.55, linewidths=0)
lims = [-0.08, 0.09]
ax.plot(lims, lims, color='#888888', lw=0.5, ls='--')
ax.set_xlim(lims); ax.set_ylim(lims)
ax.set_xlabel('Ncepi PC1', labelpad=1); ax.set_ylabel('CSCC Carcinoma*-1 PC1', labelpad=2)
ax.text(0.03, 0.96, 'r = 0.962', transform=ax.transAxes, ha='left', va='top', fontsize=5.8)
clean_ax(ax)
tag(fig, ax, 'A')

# B TAD architecture
ax = fig.add_subplot(top[1])
overlap = pd.read_csv(os.path.join(BASE, r'optimization_v6_tad_loop\06_integration\tables\TAD_v6_boundary_overlap.csv'))
ins = pd.read_csv(os.path.join(BASE, r'optimization_v6_tad_loop\06_integration\tables\TAD_v6_insulation_correlation.csv'))
ov = overlap[overlap['tol_kb'] == 40].copy()
ov['comparison'] = ov['lib_a'] + ' vs ' + ov['lib_b']
ov_mean = ov.groupby('comparison')['jaccard'].mean().reindex(['Ncepi vs Carcinoma_1', 'Ncepi vs Carcinoma_2'])
ins = ins[ins['region'].isna()].copy()
ins['comparison'] = ins['lib_a'] + ' vs ' + ins['lib_b']
ins_mean = ins.groupby('comparison')['pearson_r'].mean().reindex(['Ncepi vs Carcinoma_1', 'Ncepi vs Carcinoma_2'])
x = np.arange(2)
ax.bar(x - 0.17, ov_mean.values, width=0.30, color='#5D7F9A', label='Boundary Jaccard')
ax.bar(x + 0.17, ins_mean.values, width=0.30, color='#D39B6E', label='Insulation r')
for i, (a, b) in enumerate(zip(ov_mean.values, ins_mean.values)):
    ax.text(i - 0.17, a + 0.02, f'{a:.2f}', ha='center', fontsize=5.4)
    ax.text(i + 0.17, b + 0.02, f'{b:.2f}', ha='center', fontsize=5.4)
ax.set_xticks(x); ax.set_xticklabels(['Ncepi vs\nCarcinoma*-1', 'Ncepi vs\nCarcinoma*-2'], fontsize=5.6)
ax.set_ylim(0, 1.0); ax.set_ylabel('Concordance', labelpad=2)
ax.legend(loc='upper right', fontsize=5.2, handlelength=0.9, borderaxespad=0.2)
clean_ax(ax)
tag(fig, ax, 'B', x=0.525)

# C docking
ax = fig.add_subplot(mid[0])
dock = pd.read_csv(os.path.join(BASE, r'optimization_v4\05_drug_md\docking_results\docking_scores.csv'))
dock['receptor_short'] = dock['receptor'].str.split('_').str[0]
piv = dock.pivot_table(index='ligand', columns='receptor_short', values='best_affinity_kcal_mol')
order_lig = ['baricitinib', 'filgotinib', 'AZD1480']
piv = piv.reindex(index=order_lig, columns=['JAK1', 'JAK2'])
im = ax.imshow(piv.values, cmap='YlGnBu_r', aspect='auto')
ax.set_xticks(range(2)); ax.set_xticklabels(['JAK1', 'JAK2'], fontsize=6.2)
ax.set_yticks(range(3)); ax.set_yticklabels(['Baricitinib', 'Filgotinib', 'AZD1480'], fontsize=5.8)
for i in range(piv.shape[0]):
    for j in range(piv.shape[1]):
        ax.text(j, i, f'{piv.values[i, j]:.1f}', ha='center', va='center', fontsize=5.6,
                color='white' if piv.values[i, j] < -9.0 else 'black')
for s in ax.spines.values(): s.set_visible(False)
cbar_right(fig, im, ax, size=0.040, pad=0.03, label='kcal/mol', tick=5.2, lab=5.6)
tag(fig, ax, 'C')

# D MD ligand RMSD
ax = fig.add_subplot(mid[1])
md = pd.read_csv(os.path.join(BASE, r'optimization_v4\05_drug_md\tables\table_MD_timeseries.csv'))
md = md[md['phase'] == 'production']
palette = {'JAK2_6VN8_baricitinib': ('JAK2 + baricitinib', '#2F6B8A'),
           'JAK1_4P7E_baricitinib': ('JAK1 + baricitinib', '#7FA9C4'),
           'JAK2_6VN8_filgotinib': ('JAK2 + filgotinib', '#C45A3C'),
           'JAK1_4P7E_filgotinib': ('JAK1 + filgotinib', '#7B8B6F')}
for comp_name, (lab, col) in palette.items():
    d = md[md['complex'] == comp_name]
    ax.plot(d['time_ps'], d['ligand_rmsd_A'], lw=0.75, color=col, label=lab)
ax.axhline(2.0, color='#999999', lw=0.5, ls='--')
ax.set_xlabel('Production time (ps)', labelpad=1); ax.set_ylabel('Ligand RMSD ($\\AA$)', labelpad=2)
ax.set_xlim(5, 55); ax.set_ylim(0, 4.8)
ax.legend(loc='lower left', bbox_to_anchor=(0.0, 1.01), fontsize=4.7, ncol=2, handlelength=1.0,
          columnspacing=0.8, borderaxespad=0.0)
clean_ax(ax)
tag(fig, ax, 'D', x=ax.get_position().x0 - 0.055)

# E DepMap dependency
ax = fig.add_subplot(outer[2])
dep = pd.read_csv(os.path.join(BASE, r'optimization_v4\04_external_validation\tables\table_DepMap_cervical_gene_effect_long.csv'))
dep_genes = ['ITGB1', 'ARPC1B', 'ACTR2', 'JAK1', 'JAK2']
rng = np.random.default_rng(7)
for i, g in enumerate(dep_genes):
    vals = dep.loc[dep['gene'] == g, 'gene_effect'].dropna().values
    ax.scatter(vals, np.full(len(vals), i) + rng.normal(0, 0.055, len(vals)),
               s=5, alpha=0.55, color=C['arpc'] if g == 'ARPC1B' else (C['itg'] if g == 'ITGB1' else '#6C7A89'),
               linewidths=0)
    ax.plot([np.median(vals)], [i], marker='|', ms=10, color='#111111', mew=1.2)
ax.axvline(0, color='#888888', lw=0.5, ls='--')
ax.set_yticks(range(len(dep_genes))); ax.set_yticklabels(dep_genes, fontsize=6.2)
ax.invert_yaxis()
ax.set_xlabel('DepMap CRISPR gene effect (CESC models, n = 18)', labelpad=2)
clean_ax(ax)
tag(fig, ax, 'E')
save(fig, 'Fig7_HiC_drug_dependency')

print('All figures written to', OUT)