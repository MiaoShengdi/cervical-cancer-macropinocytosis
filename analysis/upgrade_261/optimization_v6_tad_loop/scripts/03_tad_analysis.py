# -*- coding: utf-8 -*-
"""
v6 TAD/loop step 3:
Genome-wide (chr2, chr7, chr10) TAD insulation score and boundary calling
at 40 kb resolution for Ncepi, Carcinoma*-1 and Carcinoma*-2.
Primary parameter: insulating window = 10 x 40 kb (400 kb each flank),
boundary = local minimum of log2(insulation/median), score < -0.3,
prominence >= 0.2, min distance 3 bins; score < -3 (coverage gaps) excluded.
Sensitivity: w = 8, 12 bins and threshold -0.2/-0.4.
"""
import os, json
import numpy as np
import pandas as pd
from scipy.signal import find_peaks
from scipy.stats import spearmanr, pearsonr

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v6_tad_loop"
IN = os.path.join(BASE, "results", "chrom40kb")
OUT = os.path.join(BASE, "results", "tad")
os.makedirs(OUT, exist_ok=True)

CHROMS = ["chr2", "chr7", "chr10"]
LIBS = ["Ncepi", "Carcinoma_1", "Carcinoma_2"]
BIN = 40000
W = 10

LOCI = {
    "ITGB1": {"chrom": "chr10", "tss": 33247158, "strand": "-"},
    "ARPC1B": {"chrom": "chr7", "tss": 98972352, "strand": "+"},
    "ACTR2": {"chrom": "chr2", "tss": 65454828, "strand": "+"},
}

def insulation(mat, w):
    nb = mat.shape[0]
    out = np.full(nb, np.nan, dtype=np.float64)
    for i in range(w, nb - w):
        out[i] = mat[i - w:i, i:i + w].sum()
    return out

def call_boundaries(score, thr=-0.3, prom=0.2, distance=3, gap_thr=-3.0):
    s = np.where(np.isfinite(score), score, 0.0)
    peaks, props = find_peaks(-s, prominence=prom, distance=distance)
    keep = [int(p) for p in peaks if np.isfinite(score[p]) and score[p] < thr and score[p] > gap_thr]
    excluded_gap = [int(p) for p in peaks if np.isfinite(score[p]) and score[p] <= gap_thr]
    return keep, excluded_gap, props

all_ins = []
all_bounds = []
summary = []
sensitivity = []
# cache per chrom/library
cache = {}

for chrom in CHROMS:
    for lib in LIBS:
        mat = np.load(os.path.join(IN, "%s_%s_40kb.npz" % (chrom, lib)))["mat"].astype(np.float64)
        nb = mat.shape[0]
        cache[(chrom, lib)] = mat
        for w in [8, 10, 12]:
            ins = insulation(mat, w)
            valid = np.isfinite(ins) & (ins > 0)
            med = np.median(ins[valid])
            score = np.full(nb, np.nan)
            score[valid] = np.log2(ins[valid] / med)
            if w == W:
                for i in range(nb):
                    all_ins.append(dict(chrom=chrom, library=lib, bin_40kb=i,
                                        start=1 + i * BIN, end=(i + 1) * BIN,
                                        insulation_raw=(None if not np.isfinite(ins[i]) else float(ins[i])),
                                        log2_insulation=(None if not np.isfinite(score[i]) else float(score[i])),
                                        valid=int(np.isfinite(score[i]))))
                peaks, excl, props = call_boundaries(score, thr=-0.3, prom=0.2, distance=3)
                for p in peaks:
                    all_bounds.append(dict(chrom=chrom, library=lib, bin_40kb=int(p),
                                           boundary_pos=1 + p * BIN,
                                           boundary_start=1 + p * BIN,
                                           boundary_end=(p + 1) * BIN,
                                           log2_insulation=float(score[p]),
                                           boundary_strength=float(-score[p])))
                summary.append(dict(chrom=chrom, library=lib, n_bins=nb, n_valid_bins=int(np.isfinite(score).sum()),
                                    median_insulation=float(med), n_boundaries=len(peaks),
                                    n_gap_extreme_excluded=len(excl),
                                    mean_boundary_strength=float(np.mean([-score[p] for p in peaks])),
                                    median_boundary_strength=float(np.median([-score[p] for p in peaks]))))
            # sensitivity boundary count
            for thr, prom in [(-0.2, 0.15), (-0.3, 0.2), (-0.4, 0.25)]:
                pk, ex, _ = call_boundaries(score, thr=thr, prom=prom, distance=3)
                sensitivity.append(dict(chrom=chrom, library=lib, window_kb=w * 40,
                                        threshold=thr, prominence=prom,
                                        n_boundaries=len(pk), n_gap_excluded=len(ex)))
        print("TAD done", chrom, lib, flush=True)

ins_df = pd.DataFrame(all_ins)
bounds_df = pd.DataFrame(all_bounds)
summary_df = pd.DataFrame(summary)
sens_df = pd.DataFrame(sensitivity)
ins_df.to_csv(os.path.join(OUT, "insulation_scores_40kb.csv"), index=False)
bounds_df.to_csv(os.path.join(OUT, "tad_boundaries_40kb.csv"), index=False)
summary_df.to_csv(os.path.join(OUT, "tad_summary_metrics.csv"), index=False)
sens_df.to_csv(os.path.join(OUT, "tad_boundary_sensitivity.csv"), index=False)

# ---- boundary overlap between libraries ----
overlap_rows = []
for chrom in CHROMS:
    for a, b in [("Ncepi", "Carcinoma_1"), ("Ncepi", "Carcinoma_2"), ("Carcinoma_1", "Carcinoma_2")]:
        ba = bounds_df[(bounds_df.chrom == chrom) & (bounds_df.library == a)].sort_values("bin_40kb")
        bb = bounds_df[(bounds_df.chrom == chrom) & (bounds_df.library == b)].sort_values("bin_40kb")
        for tol_bins in [1, 2]:
            matched_a = set(); matched_b = set(); shifts = []
            for idx, ra in ba.iterrows():
                if len(bb) == 0:
                    continue
                d = np.abs(bb.bin_40kb.values - ra.bin_40kb)
                j = int(np.where(d <= tol_bins)[0][0]) if np.any(d <= tol_bins) else -1
                if j >= 0:
                    matched_a.add(int(ra.bin_40kb)); matched_b.add(int(bb.iloc[j].bin_40kb))
                    shifts.append(int(bb.iloc[j].bin_40kb - ra.bin_40kb))
            n_match = len(matched_a)
            union = len(ba) + len(bb) - n_match
            overlap_rows.append(dict(chrom=chrom, lib_a=a, lib_b=b, tol_kb=tol_bins * 40,
                                     n_a=len(ba), n_b=len(bb), n_matched=n_match,
                                     frac_a_matched=(n_match / len(ba) if len(ba) else np.nan),
                                     frac_b_matched=(n_match / len(bb) if len(bb) else np.nan),
                                     jaccard=(n_match / union if union else np.nan),
                                     median_shift_bins=(float(np.median(shifts)) if shifts else np.nan)))
overlap_df = pd.DataFrame(overlap_rows)
overlap_df.to_csv(os.path.join(OUT, "tad_boundary_overlap.csv"), index=False)

# ---- insulation score correlation ----
corr_rows = []
for chrom in CHROMS:
    for a, b in [("Ncepi", "Carcinoma_1"), ("Ncepi", "Carcinoma_2"), ("Carcinoma_1", "Carcinoma_2")]:
        xa = ins_df[(ins_df.chrom == chrom) & (ins_df.library == a)].set_index("bin_40kb")["log2_insulation"]
        xb = ins_df[(ins_df.chrom == chrom) & (ins_df.library == b)].set_index("bin_40kb")["log2_insulation"]
        d = pd.concat([xa, xb], axis=1).dropna()
        d = d[(d.iloc[:, 0] > -3) & (d.iloc[:, 1] > -3)]
        r = pearsonr(d.iloc[:, 0], d.iloc[:, 1])[0]
        rs = spearmanr(d.iloc[:, 0], d.iloc[:, 1])[0]
        corr_rows.append(dict(chrom=chrom, lib_a=a, lib_b=b, n_bins=len(d), pearson_r=r, spearman_rho=rs))
# candidate +/-2Mb local correlation
for gene, cfg in LOCI.items():
    chrom = cfg["chrom"]; tss = cfg["tss"]
    for a, b in [("Ncepi", "Carcinoma_1"), ("Ncepi", "Carcinoma_2"), ("Carcinoma_1", "Carcinoma_2")]:
        xa = ins_df[(ins_df.chrom == chrom) & (ins_df.library == a)].copy()
        xb = ins_df[(ins_df.chrom == chrom) & (ins_df.library == b)].copy()
        xa["dist"] = (xa["start"] + xa["end"]) / 2 - tss
        xb["dist"] = (xb["start"] + xb["end"]) / 2 - tss
        xa = xa[xa.dist.abs() <= 2_000_000].set_index("bin_40kb")["log2_insulation"]
        xb = xb[xb.dist.abs() <= 2_000_000].set_index("bin_40kb")["log2_insulation"]
        d = pd.concat([xa, xb], axis=1).dropna()
        d = d[(d.iloc[:, 0] > -3) & (d.iloc[:, 1] > -3)]
        corr_rows.append(dict(chrom=chrom, lib_a=a, lib_b=b, n_bins=len(d),
                              pearson_r=pearsonr(d.iloc[:, 0], d.iloc[:, 1])[0],
                              spearman_rho=spearmanr(d.iloc[:, 0], d.iloc[:, 1])[0],
                              region=gene + "_+/-2Mb"))
corr_df = pd.DataFrame(corr_rows)
corr_df.to_csv(os.path.join(OUT, "tad_insulation_correlation.csv"), index=False)

# ---- candidate locus boundary / TAD annotation ----
cand_rows = []
for gene, cfg in LOCI.items():
    chrom = cfg["chrom"]; tss = cfg["tss"]; tss_bin = (tss - 1) // BIN
    for lib in LIBS:
        b = bounds_df[(bounds_df.chrom == chrom) & (bounds_df.library == lib)].sort_values("boundary_pos")
        left = b[b.boundary_pos <= tss].tail(1)
        right = b[b.boundary_pos > tss].head(1)
        score_at_tss = ins_df[(ins_df.chrom == chrom) & (ins_df.library == lib) & (ins_df.bin_40kb == tss_bin)]["log2_insulation"]
        score_at_tss = float(score_at_tss.iloc[0]) if len(score_at_tss) else np.nan
        if len(left) and len(right):
            lpos = int(left.boundary_pos.iloc[0]); rpos = int(right.boundary_pos.iloc[0])
            ldist = tss - lpos; rdist = rpos - tss
            lstr = float(left.boundary_strength.iloc[0]); rstr = float(right.boundary_strength.iloc[0])
        else:
            lpos = rpos = None; ldist = rdist = None; lstr = rstr = None
        cand_rows.append(dict(gene=gene, chrom=chrom, tss=tss, strand=cfg["strand"], library=lib,
                              tss_40kb_bin=int(tss_bin),
                              left_boundary_pos=lpos, left_dist_bp=(None if ldist is None else int(ldist)),
                              left_strength=lstr, right_boundary_pos=rpos,
                              right_dist_bp=(None if rdist is None else int(rdist)),
                              right_strength=rstr, tss_tad_start=lpos, tss_tad_end=rpos,
                              tss_tad_size_kb=(None if (lpos is None or rpos is None) else round((rpos - lpos) / 1000.0, 1)),
                              tss_log2_insulation=score_at_tss,
                              boundary_within_80kb=bool((ldist is not None and ldist <= 80000) or (rdist is not None and rdist <= 80000)),
                              boundary_within_200kb=bool((ldist is not None and ldist <= 200000) or (rdist is not None and rdist <= 200000))))
cand_df = pd.DataFrame(cand_rows)
cand_df.to_csv(os.path.join(OUT, "candidate_TSS_TAD_annotation.csv"), index=False)

# ---- boundary strength changes at shared boundaries (all 3 libs within 1 bin) ----
strength_rows = []
for chrom in CHROMS:
    ref = bounds_df[(bounds_df.chrom == chrom) & (bounds_df.library == "Ncepi")].sort_values("bin_40kb")
    for _, r in ref.iterrows():
        vals = {"chrom": chrom, "bin_40kb": int(r.bin_40kb), "boundary_pos": int(r.boundary_pos),
                "Ncepi_strength": float(r.boundary_strength)}
        ok = True
        for lib in ["Carcinoma_1", "Carcinoma_2"]:
            b = bounds_df[(bounds_df.chrom == chrom) & (bounds_df.library == lib)]
            hit = b[np.abs(b.bin_40kb - r.bin_40kb) <= 1]
            if len(hit):
                vals[lib + "_strength"] = float(hit.iloc[0].boundary_strength)
                vals[lib + "_shift_bins"] = int(hit.iloc[0].bin_40kb - r.bin_40kb)
            else:
                vals[lib + "_strength"] = np.nan; vals[lib + "_shift_bins"] = np.nan; ok = False
        vals["shared_all3"] = bool(ok)
        if ok:
            vals["delta_C1_minus_Ncepi"] = vals["Carcinoma_1_strength"] - vals["Ncepi_strength"]
            vals["delta_C2_minus_Ncepi"] = vals["Carcinoma_2_strength"] - vals["Ncepi_strength"]
        strength_rows.append(vals)
strength_df = pd.DataFrame(strength_rows)
strength_df.to_csv(os.path.join(OUT, "tad_boundary_strength_changes.csv"), index=False)

print("SUMMARY")
print(summary_df.to_string(index=False))
print("\nOVERLAP tol40kb")
print(overlap_df[overlap_df.tol_kb == 40].to_string(index=False))
print("\nCORR")
print(corr_df.to_string(index=False))
print("\nCANDIDATE TSS TAD")
print(cand_df.to_string(index=False))
print("\nSHARED boundary strength delta medians:")
sh = strength_df[strength_df.shared_all3]
print("n shared all3", len(sh))
for col in ["delta_C1_minus_Ncepi", "delta_C2_minus_Ncepi"]:
    print(col, "median %.3f, range %.2f to %.2f" % (sh[col].median(), sh[col].min(), sh[col].max()))