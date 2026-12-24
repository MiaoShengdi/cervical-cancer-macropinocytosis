# -*- coding: utf-8 -*-
"""
v6 TAD/loop step 6: prepare tidy plotting tables for R figures.
"""
import os
import numpy as np
import pandas as pd

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v6_tad_loop"
TAD = os.path.join(BASE, "results", "tad")
LOOP = os.path.join(BASE, "results", "loops")
CHR = os.path.join(BASE, "results", "chrom40kb")
PLOT = os.path.join(BASE, "results", "plot_data")
os.makedirs(PLOT, exist_ok=True)

LOCI = {
    "ITGB1": {"chrom": "chr10", "tss": 33247158, "strand": "-"},
    "ARPC1B": {"chrom": "chr7", "tss": 98972352, "strand": "+"},
    "ACTR2": {"chrom": "chr2", "tss": 65454828, "strand": "+"},
}
LIBS = ["Ncepi", "Carcinoma_1", "Carcinoma_2"]
BIN = 40000

ins = pd.read_csv(os.path.join(TAD, "insulation_scores_40kb.csv"))
bounds = pd.read_csv(os.path.join(TAD, "tad_boundaries_40kb.csv"))

# --- TAD tracks +/- 2 Mb ---
tracks = []
bnd_rows = []
for gene, cfg in LOCI.items():
    chrom = cfg["chrom"]; tss = cfg["tss"]
    sub = ins[(ins.chrom == chrom)].copy()
    sub["rel_kb"] = ((sub.start + sub.end) / 2.0 - tss) / 1000.0
    sub = sub[sub.rel_kb.abs() <= 2000]
    sub = sub[np.isfinite(sub.log2_insulation)]
    sub = sub[sub.log2_insulation > -3]  # exclude extreme coverage gaps
    for _, r in sub.iterrows():
        tracks.append(dict(gene=gene, chrom=chrom, library=r.library,
                           rel_kb=round(r.rel_kb, 1), score=round(r.log2_insulation, 4)))
    b = bounds[bounds.chrom == chrom].copy()
    b["rel_kb"] = (b.boundary_pos - tss) / 1000.0
    b = b[b.rel_kb.abs() <= 2000]
    for _, r in b.iterrows():
        bnd_rows.append(dict(gene=gene, chrom=chrom, library=r.library,
                             rel_kb=round(r.rel_kb, 1), boundary_pos=int(r.boundary_pos),
                             strength=round(r.boundary_strength, 4), score=round(r.log2_insulation, 4)))
pd.DataFrame(tracks).to_csv(os.path.join(PLOT, "plot_TAD_tracks_40kb.csv"), index=False)
pd.DataFrame(bnd_rows).to_csv(os.path.join(PLOT, "plot_TAD_boundaries_candidate.csv"), index=False)

# --- ARPC1B +1.07 Mb boundary zoom ---
arpc = ins[ins.chrom == "chr7"].copy()
arpc["pos_mb"] = (arpc.start + arpc.end) / 2.0 / 1e6
arpc = arpc[(arpc.pos_mb >= 99.7) & (arpc.pos_mb <= 101.3) & np.isfinite(arpc.log2_insulation)]
arpc[["library", "pos_mb", "log2_insulation", "insulation_raw"]].to_csv(
    os.path.join(PLOT, "plot_ARPC1B_boundary_zoom.csv"), index=False)

# --- contact maps +/-1.2 Mb at 40 kb, O/E ---
cm = []
for gene, cfg in LOCI.items():
    chrom = cfg["chrom"]; tss = cfg["tss"]; tb = (tss - 1) // BIN
    for lib in LIBS:
        mat = np.load(os.path.join(CHR, "%s_%s_40kb.npz" % (chrom, lib)))["mat"].astype(np.float64)
        nb = mat.shape[0]
        exp = np.zeros(nb)
        for d in range(1, nb):
            exp[d] = np.diag(mat, d).mean()
        for y in range(tb - 30, tb + 31):
            for x in range(tb - 30, tb + 31):
                d = abs(x - y)
                oe = mat[y, x] / exp[d] if d > 0 and exp[d] > 0 else np.nan
                cm.append(dict(gene=gene, library=lib,
                               x_rel_kb=(x - tb) * 40, y_rel_kb=(y - tb) * 40,
                               obs=int(mat[y, x]), oe=round(float(oe), 4) if np.isfinite(oe) else None))
pd.DataFrame(cm).to_csv(os.path.join(PLOT, "plot_contact_maps_OE_40kb.csv"), index=False)

# --- loop annotations (primary clusters only) ---
cl = pd.read_csv(os.path.join(LOOP, "TSS_anchor_robust_clusters.csv"))
ann = []
for gene, cfg in LOCI.items():
    sub = cl[cl.gene == gene].copy()
    # primary = highest mean_oe_cluster; for ARPC1B keep both clusters (two flanking domains)
    if gene == "ARPC1B":
        sel = sub.sort_values("cluster_id")
    else:
        sel = sub.sort_values("mean_oe_cluster", ascending=False).head(1)
    tb = (cfg["tss"] - 1) // BIN
    for _, r in sel.iterrows():
        # use peak bin as anchor
        pk = int(r.peak_rel_bin)
        ann.append(dict(gene=gene, cluster_id=int(r.cluster_id),
                        label="%s kb" % r.rel_kb_start if r.rel_kb_start == r.rel_kb_end else "%s to %s kb" % (r.rel_kb_start, r.rel_kb_end),
                        target_rel_kb=pk * 40, peak_rel_kb=pk * 40, mean_oe=round(r.mean_oe_cluster, 2),
                        is_primary=(r.cluster_id == sub.sort_values("mean_oe_cluster", ascending=False).iloc[0].cluster_id)))
pd.DataFrame(ann).to_csv(os.path.join(PLOT, "plot_loop_annotations.csv"), index=False)

# --- smoothed TSS anchored O/E (3-bin running sum) ---
prof = pd.read_csv(os.path.join(LOOP, "TSS_anchor_profiles_40kb.csv"))
sm = []
for gene in ["ITGB1", "ARPC1B", "ACTR2"]:
    for lib in LIBS:
        s = prof[(prof.gene == gene) & (prof.library == lib) & (prof.rel_bin.abs() >= 2) & (prof.rel_bin.abs() <= 30)].sort_values("rel_bin")
        obs = s.obs.values.astype(float); exp = s.expected.values.astype(float); rel = s.rel_bin.values
        for i in range(len(s)):
            if i == 0 or i == len(s) - 1:
                continue
            o = obs[i - 1] + obs[i] + obs[i + 1]
            e = exp[i - 1] + exp[i] + exp[i + 1]
            sm.append(dict(gene=gene, library=lib, rel_kb=int(rel[i] * 40),
                           obs_3bin=o, exp_3bin=e, oe_smooth=round(o / e, 3) if e > 0 else np.nan))
pd.DataFrame(sm).to_csv(os.path.join(PLOT, "plot_TSS_profiles_smoothed.csv"), index=False)
print("plot data written to", PLOT)