# -*- coding: utf-8 -*-
"""v41 Figure 5: independent-section spatial specificity and weighting sensitivity."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
ST = os.path.join(BASE, "08_manuscript", "v41_high_density", "source_tables")
OUT = os.path.join(BASE, "08_manuscript", "v41_high_density", "figures_main")
IND = os.path.join(BASE, "optimization_v8_public_validation", "results", "spatial_independent_validation")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 6.4, "axes.labelsize": 6.8,
    "xtick.labelsize": 6.0, "ytick.labelsize": 6.0, "legend.fontsize": 5.4,
    "axes.linewidth": 0.6, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2.2, "ytick.major.size": 2.2, "figure.dpi": 300,
    "savefig.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42,
})

def clean(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

def tag(fig, ax, letter, dx=-0.085, dy=0.035):
    pos = ax.get_position()
    fig.text(pos.x0 + dx, pos.y1 + dy, letter, fontsize=12, fontweight="bold", va="top")

fig = plt.figure(figsize=(7.2, 6.5))
gs = fig.add_gridspec(2, 2, width_ratios=[1.12, 1.0], height_ratios=[1.0, 1.02],
                      hspace=0.46, wspace=0.42, left=0.105, right=0.975, top=0.945, bottom=0.095)

# ---------------- A: spot-level z-scores ----------------
ax = fig.add_subplot(gs[0, 0])
ind = pd.read_csv(os.path.join(IND, "ind_spatial_spot_level.csv.gz"),
                  usecols=["SpotType", "MPscore_z", "ITGB1_z", "ARPC1B_z", "ACTR2_z"])
present = [x for x in ["Normal", "Malignant"] if x in ind["SpotType"].unique()]
feats = [("MPscore_z", "MPscore"), ("ITGB1_z", "ITGB1"), ("ARPC1B_z", "ARPC1B"), ("ACTR2_z", "ACTR2")]
for j, (feat, flab) in enumerate(feats):
    for k, st in enumerate(present):
        vals = ind.loc[ind["SpotType"] == st, feat].dropna().values
        pos = j + (k - 0.5) * 0.34
        bp = ax.boxplot([vals], positions=[pos], widths=0.26, patch_artist=True, showfliers=False,
                        medianprops=dict(color="#222222", lw=0.75),
                        whiskerprops=dict(lw=0.55), capprops=dict(lw=0.55), boxprops=dict(lw=0.45))
        bp["boxes"][0].set_facecolor("#A9BDCB" if k == 0 else "#D98C6E")
        bp["boxes"][0].set_alpha(0.92)
ax.axhline(0, color="#8A8A8A", lw=0.5, ls="--")
ax.set_xlim(-0.5, len(feats) - 0.5)
ax.set_xticks(range(len(feats))); ax.set_xticklabels([f[1] for f in feats], fontsize=6.2)
ax.set_ylabel("Spot z-score", labelpad=2)
handles = [Rectangle((0, 0), 1, 1, color="#A9BDCB"), Rectangle((0, 0), 1, 1, color="#D98C6E")]
ax.legend(handles, ["Normal", "Malignant"], loc="upper right", ncol=2, fontsize=5.2,
          frameon=False, handlelength=1.0, columnspacing=0.8, borderaxespad=0.2)
clean(ax); tag(fig, ax, "A", dx=-0.085, dy=0.030)

# ---------------- B: four weighting schemes ----------------
ax = fig.add_subplot(gs[0, 1])
w = pd.read_csv(os.path.join(ST, "v41_weighting_scheme_ranges.csv"))
order = ["ITGB1", "ARPC1B", "ACTR2", "MPscore"]
w = w.set_index("feature").loc[order].reset_index()
schemes = [("unweighted", "Unweighted", "#6C8A9A", "o", -0.24),
           ("depth_weighted", "Depth-weighted", "#246B73", "s", -0.08),
           ("common_window_5k_15k", "Common 5k–15k", "#D98C6E", "^", 0.08),
           ("nCount_decile_permutation", "nCount-decile", "#8B6C9C", "D", 0.24)]
ax.axvline(0, color="#8A8A8A", lw=0.55, ls="--")
for i, row in w.iterrows():
    y = len(w) - 1 - i
    lo = min(row[s[0]] for s in schemes); hi = max(row[s[0]] for s in schemes)
    ax.plot([lo, hi], [y, y], color="#C9C9C9", lw=1.6, zorder=1)
    for col, lab, c, mk, off in schemes:
        ax.plot(row[col], y + off, marker=mk, ms=3.8, color=c, mec="white", mew=0.35, zorder=3)
ax.set_yticks(range(len(w))); ax.set_yticklabels(order[::-1], fontsize=6.2)
ax.set_ylim(-0.6, len(w) - 0.4)
ax.set_xlim(-0.55, 0.62)
ax.set_xlabel("Malignant − normal difference", labelpad=2)
handles = [plt.Line2D([0], [0], marker=s[3], color="none", markerfacecolor=s[2], markeredgecolor="white",
                      ms=4.0, label=s[1]) for s in schemes]
ax.legend(handles=handles, loc="upper right", ncol=2, fontsize=5.0, frameon=False,
          handlelength=0.9, columnspacing=0.7, labelspacing=0.35, borderaxespad=0.1)
clean(ax); tag(fig, ax, "B", dx=-0.085, dy=0.030)

# ---------------- C: transcriptome distribution ----------------
ax = fig.add_subplot(gs[1, 0])
allg = pd.read_csv(os.path.join(ST, "v41_ind_all_gene_malignant_normal_summary.csv"),
                   usecols=["gene", "standardized_diff"])
vals = allg["standardized_diff"].dropna().values
stats = pd.read_csv(os.path.join(ST, "v41_mp_distribution_stats.csv"))
mp = float(stats.loc[stats["metric"] == "unweighted_standardized_diff_mp", "value"].iloc[0])
ax.hist(vals, bins=180, range=(-3.2, 3.2), color="#A9BDCB", edgecolor="none", density=True, alpha=0.95)
ax.axvline(mp, color="#B04A3A", lw=1.1, ls="--", zorder=4)
ymax = ax.get_ylim()[1]
ax.text(mp + 0.06, ymax * 0.90, "MPscore", color="#B04A3A", fontsize=5.8, va="top")
ax.set_xlim(-3.2, 3.2)
ax.set_xlabel("Unweighted standardized difference (malignant − normal)", labelpad=2)
ax.set_ylabel("Gene density", labelpad=2)
clean(ax); tag(fig, ax, "C", dx=-0.085, dy=0.032)

# ---------------- D: module decomposition ----------------
ax = fig.add_subplot(gs[1, 1])
mod = pd.read_csv(os.path.join(ST, "v40_module_signed_mp_score.csv"))
mod = mod[mod["score_id"].str.startswith("module_")].copy()
mod["letter"] = mod["score_id"].str.replace("module_", "", regex=False)
mod["letter"] = mod["letter"] + ": " + mod["score_label"].str.replace("Module [A-F]: ", "", regex=True)
# shorten long labels
short = {"A": "A Upstream signalling", "B": "B Cytoskeleton/protrusion", "C": "C Phospholipid metabolism",
         "D": "D Maturation/trafficking", "E": "E Adhesion/microenvironment", "F": "F Transcriptional/stress"}
mod["lab"] = mod["score_id"].str.replace("module_", "", regex=False).map(short)
mod = mod.iloc[::-1].reset_index(drop=True)
for i, r in mod.iterrows():
    y = len(mod) - 1 - i
    ax.plot([r["ci_low"], r["ci_high"]], [y + 0.14, y + 0.14], color="#246B73", lw=1.0, zorder=2)
    ax.plot(r["depth_weighted_diff"], y + 0.14, "o", ms=3.3, color="#246B73", zorder=3)
    se = r["wls_epithelial_se"]
    ax.plot([r["wls_epithelial_beta"] - 1.96 * se, r["wls_epithelial_beta"] + 1.96 * se],
            [y - 0.14, y - 0.14], color="#7B5E8A", lw=1.0, zorder=2)
    ax.plot(r["wls_epithelial_beta"], y - 0.14, "o", ms=3.3, color="#7B5E8A", zorder=3)
ax.axvline(0, color="#8A8A8A", lw=0.55, ls="--")
ax.set_yticks(range(len(mod))); ax.set_yticklabels(mod["lab"][::-1], fontsize=5.2)
ax.set_ylim(-0.55, len(mod) - 0.45)
ax.set_xlim(-0.38, 0.50)
ax.set_xlabel("Standardized difference (95% CI)", labelpad=2)
h = [plt.Line2D([0], [0], marker="o", color="#246B73", lw=1.0, ms=3.4, label="Depth-weighted"),
     plt.Line2D([0], [0], marker="o", color="#7B5E8A", lw=1.0, ms=3.4, label="Epithelial-adjusted WLS")]
ax.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=5.0,
          frameon=False, handlelength=1.2, columnspacing=0.8, borderaxespad=0.1)
clean(ax); tag(fig, ax, "D", dx=-0.085, dy=0.032)

for ext in ["png", "pdf"]:
    fig.savefig(os.path.join(OUT, f"Fig5_spatial_transcriptomics.{ext}"), dpi=300)
plt.close(fig)
print("saved Fig5")