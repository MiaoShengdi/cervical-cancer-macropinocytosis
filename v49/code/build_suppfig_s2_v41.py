# -*- coding: utf-8 -*-
"""Supplementary Figure S2: nine-gene extension across bulk CSCC, independent spatial, TCGA-CSCC OS and GSE44001 DFS."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
ST = os.path.join(BASE, "08_manuscript", "v41_high_density", "source_tables")
OUT = os.path.join(BASE, "08_manuscript", "v41_high_density", "figures_supp")
os.makedirs(OUT, exist_ok=True)
GENES = ["GSK3B", "ARPC1B", "PIK3CA", "ITGB1", "SLC38A7", "ARPC5", "PARD6B", "CTNNB1", "DHODH"]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.0, "axes.linewidth": 0.6,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.labelsize": 6.2, "ytick.labelsize": 6.2,
    "figure.dpi": 300, "savefig.dpi": 300})
C_UP, C_DN, C_GREY = "#B5432A", "#2B6CB0", "#6B7280"

def clean(ax, left=True):
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)

def tag(fig, ax, letter, x=0.012, dy=0.008):
    fig.text(x, ax.get_position().y1 + dy, letter, fontsize=11, fontweight="bold", va="top", ha="left")

fig = plt.figure(figsize=(7.2, 5.8))
gs = fig.add_gridspec(2, 2, left=0.11, right=0.98, top=0.96, bottom=0.10, wspace=0.55, hspace=0.42)
axA = fig.add_subplot(gs[0, 0]); axB = fig.add_subplot(gs[0, 1]); axC = fig.add_subplot(gs[1, 0]); axD = fig.add_subplot(gs[1, 1])
for ax in [axA, axB, axC, axD]:
    clean(ax)

bulk = pd.read_csv(os.path.join(ST, "v39_MP110_CSCC_bulk_screen.csv")).set_index("gene").loc[GENES]
y = np.arange(len(GENES))[::-1]
axA.barh(y, bulk.logFC_random.values, color=[C_UP if v > 0 else C_DN for v in bulk.logFC_random.values], height=0.62)
axA.axvline(0, color="black", lw=0.6)
axA.set_yticks(y); axA.set_yticklabels(GENES, fontsize=6.4)
axA.set_xlabel("CSCC meta-analysis log2 fold change")
axA.set_xlim(-1.15, 1.15)
for yy, v in zip(y, bulk.logFC_random.values):
    axA.text(v + (0.04 if v > 0 else -0.04), yy, "%.2f" % v, va="center", ha="left" if v > 0 else "right", fontsize=5.4)
tag(fig, axA, "A")

sp = pd.read_csv(os.path.join(ST, "v41_independent_spatial_9genes.csv")).set_index("gene").loc[GENES]
axB.errorbar(sp.depth_weighted_diff.values, y, xerr=[sp.depth_weighted_diff.values - sp.ci_low.values, sp.ci_high.values - sp.depth_weighted_diff.values], fmt="o", ms=3.6, lw=1.0, color="#333333", ecolor="#777777", capsize=1.5)
axB.axvline(0, color="black", lw=0.6, ls="--")
axB.set_yticks(y); axB.set_yticklabels(GENES, fontsize=6.4)
axB.set_xlabel("Depth-weighted malignant − normal difference")
axB.set_xlim(-0.62, 0.32)
tag(fig, axB, "B")

tc = pd.read_csv(os.path.join(ST, "v41_tcga_survival_9genes.csv"))
tc = tc[tc.cohort.str.contains("CSCC")].set_index("gene").loc[GENES]
axC.errorbar(tc.HR.values, y, xerr=[tc.HR.values - tc.CI_low.values, tc.CI_high.values - tc.HR.values], fmt="o", ms=3.6, lw=1.0, color=C_UP, ecolor="#C98A73", capsize=1.5)
axC.axvline(1, color="black", lw=0.6, ls="--")
axC.set_xscale("log"); axC.set_xticks([0.6, 0.8, 1, 1.5, 2.5]); axC.set_xticklabels(["0.6", "0.8", "1", "1.5", "2.5"], fontsize=5.6)
axC.set_yticks(y); axC.set_yticklabels(GENES, fontsize=6.4)
axC.set_xlabel("TCGA-CSCC overall survival, HR per SD")
axC.set_xlim(0.55, 3.0)
tag(fig, axC, "C")

gs44 = pd.read_csv(os.path.join(ST, "v41_gse44001_dfs_9genes.csv")).set_index("gene").loc[GENES]
axD.errorbar(gs44.HR_uni.values, y, xerr=[gs44.HR_uni.values - gs44.CI_low_uni.values, gs44.CI_high_uni.values - gs44.HR_uni.values], fmt="o", ms=3.6, lw=1.0, color=C_DN, ecolor="#8FB3D9", capsize=1.5)
axD.axvline(1, color="black", lw=0.6, ls="--")
axD.set_xscale("log"); axD.set_xticks([0.6, 0.8, 1, 1.5, 2.5]); axD.set_xticklabels(["0.6", "0.8", "1", "1.5", "2.5"], fontsize=5.6)
axD.set_yticks(y); axD.set_yticklabels(GENES, fontsize=6.4)
axD.set_xlabel("GSE44001 DFS, HR per SD (univariable)")
axD.set_xlim(0.55, 3.0)
tag(fig, axD, "D")

for ext in ["png", "pdf"]:
    fig.savefig(os.path.join(OUT, "Supplementary_Figure_S2_nine_gene_audit." + ext), dpi=300)
plt.close(fig)
print("saved Supplementary Figure S2")