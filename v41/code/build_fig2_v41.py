# -*- coding: utf-8 -*-
"""Build v41 Figure 2: nine-gene TCGA multi-omics, survival and marker-score panels."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import matplotlib.ticker as mticker

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
ROOT = os.path.join(BASE, r"08_manuscript\v41_high_density")
ST = os.path.join(ROOT, "source_tables")
OUT = os.path.join(ROOT, "figures_main")

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 6.6,
    "axes.linewidth": 0.6, "axes.edgecolor": "#333333",
    "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2.2, "ytick.major.size": 2.2,
    "xtick.labelsize": 6.0, "ytick.labelsize": 6.2,
    "legend.fontsize": 5.8, "legend.frameon": False,
    "savefig.dpi": 300, "figure.dpi": 300,
})
BLUE = "#2F6B8A"; ORANGE = "#C45A3C"; GREY = "#8D99AE"; NAVY = "#243B53"

genes = ["GSK3B", "ARPC1B", "PIK3CA", "ITGB1", "SLC38A7", "ARPC5", "PARD6B", "CTNNB1", "DHODH"]
summ = pd.read_csv(os.path.join(ST, "v41_tcga_9genes_summary.csv")).set_index("gene").loc[genes]
surv = pd.read_csv(os.path.join(ST, "v41_tcga_survival_9genes.csv"))
surv["cohort"] = surv["cohort"].str.strip()
mark = pd.read_csv(os.path.join(ST, "v41_tcga_9genes_scc_marker_correlations.csv"))
path = pd.read_csv(os.path.join(ST, "table_pathway_target_cor_by_histology.csv"))
path = path[path["histology"] == "SCC"]

fig = plt.figure(figsize=(7.2, 8.9))
gs = fig.add_gridspec(3, 1, height_ratios=[2.45, 2.35, 2.65], hspace=0.50,
                      left=0.135, right=0.905, top=0.965, bottom=0.055)

def letter(ax, s, dx=0.045, dy=0.012):
    b = ax.get_position()
    fig.text(b.x0 - dx, b.y1 + dy, s, fontsize=11, fontweight="bold", va="top", ha="left", color="#111111")

def clean(ax, left=True, bottom=True, right=False, top=False):
    ax.spines["top"].set_visible(top)
    ax.spines["right"].set_visible(right)
    ax.spines["left"].set_visible(left)
    ax.spines["bottom"].set_visible(bottom)

# ---------------- A: multi-omics correlations (9 x 7) ----------------
subA = gs[0].subgridspec(1, 2, width_ratios=[2.25, 1.0], wspace=0.62)
axA = fig.add_subplot(subA[0, 0])
cols = [("cnv_rho", "CNV"), ("methylation_rho", "Methylation"), ("tme_Macrophage_rho", "Macrophage"),
        ("tme_CAF_rho", "CAF"), ("tme_T_cell_rho", "T cell"), ("tme_Cytotoxic_rho", "Cytotoxic"),
        ("tme_Endothelial_rho", "Endothelial")]
M = summ[[c for c, _ in cols]].to_numpy(dtype=float)
imA = axA.imshow(M, cmap="RdBu_r", vmin=-0.7, vmax=0.7, aspect="auto")
axA.set_xticks(range(len(cols))); axA.set_xticklabels([l for _, l in cols], rotation=32, ha="right")
axA.set_yticks(range(len(genes))); axA.set_yticklabels(genes, fontsize=6.6)
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        v = M[i, j]
        axA.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=5.5,
                 color="white" if abs(v) > 0.48 else "#222222")
axA.set_title("TCGA-CESC: nine-gene multi-omics correlations (n = 303)", fontsize=7.0, pad=5, loc="left")
axA.tick_params(length=0)
cax = axA.inset_axes([1.025, 0.0, 0.035, 1.0])
cb = fig.colorbar(imA, cax=cax); cb.set_label("Spearman rho", fontsize=5.6, labelpad=2)
cb.ax.tick_params(labelsize=5.2, length=1.8, width=0.4)
letter(axA, "A", dx=0.055)

# ---------------- B: four-block variance R2 ----------------
axB = fig.add_subplot(subA[0, 1])
r2 = summ["var_r2"].to_numpy(dtype=float) * 100
yp = np.arange(len(genes))
colors = [BLUE if g not in ("ACTR2",) else GREY for g in genes]
axB.barh(yp, r2, color=colors, height=0.68, edgecolor="white", linewidth=0.3)
for y, v in zip(yp, r2):
    axB.text(v + 1.2, y, f"{v:.1f}", va="center", ha="left", fontsize=5.5, color="#333333")
axB.set_yticks(yp); axB.set_yticklabels(genes, fontsize=6.0)
axB.invert_yaxis()
axB.set_xlim(0, 62); axB.set_xlabel("Four-block R² (%)", fontsize=6.4)
axB.set_title("Four-block model R² (n = 290)", fontsize=6.5, pad=5, loc="left")
axB.grid(axis="x", color="#E7E7E7", lw=0.5)
axB.set_axisbelow(True)
clean(axB, left=False, bottom=True)
axB.tick_params(axis="y", length=0)
letter(axB, "B", dx=0.045)

# ---------------- C: pathway correlations (focal three) ----------------
subC = gs[1].subgridspec(1, 2, width_ratios=[1.12, 1.8], wspace=0.55)
axC = fig.add_subplot(subC[0, 0])
keep = ["HALLMARK_TGF_BETA_SIGNALING", "KEGG_FOCAL_ADHESION", "KEGG_ECM_RECEPTOR_INTERACTION",
        "PID_INTEGRIN1_PATHWAY", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
        "KEGG_REGULATION_OF_ACTIN_CYTOSKELETON", "HALLMARK_IL6_JAK_STAT3_SIGNALING",
        "HALLMARK_INTERFERON_GAMMA_RESPONSE", "MP110_macropinocytosis", "HALLMARK_HYPOXIA"]
label_map = {"HALLMARK_TGF_BETA_SIGNALING": "TGF-beta", "KEGG_FOCAL_ADHESION": "Focal adhesion",
             "KEGG_ECM_RECEPTOR_INTERACTION": "ECM-receptor", "PID_INTEGRIN1_PATHWAY": "Integrin1",
             "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION": "EMT",
             "KEGG_REGULATION_OF_ACTIN_CYTOSKELETON": "Actin cytoskel.",
             "HALLMARK_IL6_JAK_STAT3_SIGNALING": "IL6-JAK-STAT3",
             "HALLMARK_INTERFERON_GAMMA_RESPONSE": "IFN-gamma",
             "MP110_macropinocytosis": "Macropinocytosis", "HALLMARK_HYPOXIA": "Hypoxia"}
focal = ["ITGB1", "ARPC1B", "ACTR2"]
piv = path[path["pathway"].isin(keep)].pivot(index="pathway", columns="target", values="rho").loc[keep, focal]
for yi, pw in enumerate(keep):
    for xi, g in enumerate(focal):
        v = float(piv.loc[pw, g])
        axC.scatter(xi, yi, s=14 + 180 * abs(v), c=[v], cmap="RdBu_r", vmin=-0.7, vmax=0.7,
                    edgecolor="#333333", linewidth=0.35, zorder=3)
axC.set_xticks(range(3)); axC.set_xticklabels(focal, rotation=30, ha="right")
axC.set_yticks(range(len(keep))); axC.set_yticklabels([label_map[k] for k in keep], fontsize=6.0)
axC.set_xlim(-0.6, 2.6); axC.set_ylim(len(keep) - 0.4, -0.6)
axC.grid(color="#EDEDED", lw=0.45); axC.set_axisbelow(True)
axC.set_title("Pathway correlations (focal three)", fontsize=6.7, pad=5, loc="left")
clean(axC, left=True, bottom=True)
axC.tick_params(length=0)
letter(axC, "C", dx=0.055)

# ---------------- D: survival forest (nine genes, two cohorts) ----------------
axD = fig.add_subplot(subC[0, 1])
cs = surv[surv["cohort"] == "TCGA-CESC CSCC"].set_index("gene").loc[genes]
ad = surv[surv["cohort"] == "TCGA-CESC ADC"].set_index("gene").loc[genes]
yp = np.arange(len(genes))
axD.axvline(1.0, color="#999999", lw=0.6, ls=(0, (3, 2)), zorder=0)
axD.errorbar(cs["HR"], yp - 0.15, xerr=[cs["HR"] - cs["CI_low"], cs["CI_high"] - cs["HR"]],
             fmt="o", ms=3.8, color=BLUE, ecolor=BLUE, elinewidth=0.8, capsize=0, label="_nolegend_")
axD.errorbar(ad["HR"], yp + 0.15, xerr=[ad["HR"] - ad["CI_low"], ad["CI_high"] - ad["HR"]],
             fmt="s", ms=3.4, color=ORANGE, ecolor=ORANGE, elinewidth=0.8, capsize=0, label="_nolegend_")
axD.set_xscale("log")
axD.set_xticks([0.5, 1, 2, 4]); axD.set_xticklabels(["0.5", "1", "2", "4"])
axD.xaxis.set_minor_locator(mticker.NullLocator())
axD.set_xlim(0.45, 5.8)
axD.set_yticks(yp); axD.set_yticklabels(genes, fontsize=6.2)
axD.invert_yaxis()
axD.set_xlabel("HR per SD (95% CI, log scale)", fontsize=6.4)
axD.set_title("Univariable OS: CSCC (blue circles) vs ADC (orange squares)", fontsize=6.3, pad=5, loc="left")

axD.grid(axis="x", color="#F0F0F0", lw=0.45); axD.set_axisbelow(True)
clean(axD, left=True, bottom=True)
letter(axD, "D", dx=0.055)

# ---------------- E: marker-score correlations (9 x 9) ----------------
axE = fig.add_subplot(gs[2])
comps = ["B/Plasma", "Endothelial", "Fibroblast", "Macrophage", "Mast", "Neutrophil", "SMC", "T cell", "Epithelial"]
mat = mark.pivot(index="gene", columns="compartment", values="rho").loc[genes, comps].to_numpy(dtype=float)
fdr = mark.pivot(index="gene", columns="compartment", values="fdr").loc[genes, comps].to_numpy(dtype=float)
imE = axE.imshow(mat, cmap="RdBu_r", vmin=-0.45, vmax=0.45, aspect="auto")
axE.set_xticks(range(len(comps))); axE.set_xticklabels(comps, rotation=30, ha="right", fontsize=6.2)
axE.set_yticks(range(len(genes))); axE.set_yticklabels(genes, fontsize=6.4)
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        v = mat[i, j]
        star = "*" if fdr[i, j] < 0.05 else ""
        axE.text(j, i, f"{v:.2f}{star}", ha="center", va="center", fontsize=5.7,
                 color="white" if abs(v) > 0.30 else "#222222",
                 fontweight="bold" if fdr[i, j] < 0.05 else "normal")
axE.tick_params(length=0)
axE.set_title("Bulk marker-score correlations in 250 primary SCC tumours (asterisk: FDR < 0.05)", fontsize=7.0, pad=5, loc="left")
caxE = axE.inset_axes([1.018, 0.0, 0.021, 1.0])
cbE = fig.colorbar(imE, cax=caxE); cbE.set_label("Spearman rho", fontsize=5.6, labelpad=2)
cbE.ax.tick_params(labelsize=5.2, length=1.8, width=0.4)
letter(axE, "E", dx=0.055)

for ext in ["png", "pdf"]:
    fig.savefig(os.path.join(OUT, f"Fig2_TCGA_multiomics_survival.{ext}"), dpi=300)
plt.close(fig)
print("saved Fig2 v41; shape A", M.shape, "E", mat.shape)

