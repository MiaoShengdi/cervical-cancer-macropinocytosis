# -*- coding: utf-8 -*-
"""
v6 TAD/loop step 4:
Genome-wide (chr2, chr7, chr10) candidate chromatin loop calling at 40 kb
and candidate-gene TSS-anchored loop/contact profiling.
Loop caller (exploratory, single-library descriptive):
  observed >= 12 raw counts; distance 80 kb - 2 Mb (2-50 bins of 40 kb);
  O/E >= 2.0 (O/E from chromosome-wide distance-decay expectation);
  local donut enrichment >= 1.5 (9x9 neighborhood excluding 3x3 center);
  5x5 local maximum of O/E; greedy non-maximum suppression (Chebyshev <= 2 bins).
TSS-anchored profiling:
  row of the 40 kb bin containing the TSS; O/E against chromosome-wide distance
  expectation; anchor-normalized fraction per million TSS-anchor contacts within
  +/- 2 Mb and distance 80 kb-2 Mb.
"""
import os, time
import numpy as np
import pandas as pd
from scipy.ndimage import maximum_filter, uniform_filter
from scipy.stats import pearsonr, spearmanr

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v6_tad_loop"
IN = os.path.join(BASE, "results", "chrom40kb")
OUT = os.path.join(BASE, "results", "loops")
os.makedirs(OUT, exist_ok=True)

CHROMS = ["chr2", "chr7", "chr10"]
LIBS = ["Ncepi", "Carcinoma_1", "Carcinoma_2"]
BIN = 40000
LOCI = {
    "ITGB1": {"chrom": "chr10", "tss": 33247158, "strand": "-"},
    "ARPC1B": {"chrom": "chr7", "tss": 98972352, "strand": "+"},
    "ACTR2": {"chrom": "chr2", "tss": 65454828, "strand": "+"},
}

def expected_by_distance(mat):
    nb = mat.shape[0]
    exp = np.zeros(nb, dtype=np.float64)
    # full symmetric matrix; mean of diagonal d over all nb-d unordered pairs (diag returns copy; fine)
    for d in range(1, nb):
        exp[d] = np.diag(mat, d).mean()
    return exp

def compute_oe(mat, exp):
    nb = mat.shape[0]
    oe = np.zeros_like(mat, dtype=np.float32)
    for d in range(1, nb):
        mu = exp[d]
        if mu <= 0:
            continue
        vals = np.diag(mat, d)
        v = (vals / mu).astype(np.float32)
        idx = np.arange(nb - d)
        oe[idx, idx + d] = v
        oe[idx + d, idx] = v
    return oe

def call_loops(mat, chrom, lib, min_obs=12, min_oe=2.0, min_loc=1.5, dmin=2, dmax=50):
    mat = mat.astype(np.float64)
    nb = mat.shape[0]
    exp = expected_by_distance(mat)
    oe = compute_oe(mat, exp)
    maxf = maximum_filter(oe, size=5, mode="constant")
    # local donut background: mean of 9x9 excluding 3x3 center
    s9 = uniform_filter(mat, size=9, mode="constant") * 81.0
    s3 = uniform_filter(mat, size=3, mode="constant") * 9.0
    bg = np.maximum((s9 - s3) / 72.0, 0.05)
    loc = mat / bg

    # distance mask in upper triangle
    dist_mask = np.zeros_like(mat, dtype=bool)
    for d in range(dmin, dmax + 1):
        if d >= nb:
            break
        idx = np.arange(nb - d)
        dist_mask[idx, idx + d] = True
    cand = dist_mask & (mat >= min_obs) & (oe >= min_oe) & (loc >= min_loc) & (oe >= maxf - 1e-10)
    ys, xs = np.where(np.triu(cand, k=1))
    order = np.argsort(-oe[ys, xs])
    ys = ys[order]; xs = xs[order]
    kept = []
    kept_y = []; kept_x = []
    for y, x in zip(ys, xs):
        ok = True
        for ky, kx in zip(kept_y, kept_x):
            if max(abs(int(y) - ky), abs(int(x) - kx)) <= 2:
                ok = False; break
        if ok:
            kept.append((int(y), int(x), int(round(mat[y, x])), float(exp[x - y]), float(oe[y, x]), float(loc[y, x])))
            kept_y.append(int(y)); kept_x.append(int(x))
    rows = []
    for y, x, obs, e, oev, locv in kept:
        rows.append(dict(chrom=chrom, library=lib, bin1=y, bin2=x,
                         start1=1 + y * BIN, end1=(y + 1) * BIN,
                         start2=1 + x * BIN, end2=(x + 1) * BIN,
                         distance_kb=(x - y) * 40, obs=obs, expected=round(e, 3),
                         oe=round(oev, 3), local_enrichment=round(locv, 3)))
    return pd.DataFrame(rows), exp, oe, loc

loop_tables = []
tss_profiles = []
tss_summary_rows = []
for chrom in CHROMS:
    for lib in LIBS:
        t0 = time.time()
        mat = np.load(os.path.join(IN, "%s_%s_40kb.npz" % (chrom, lib)))["mat"].astype(np.float64)
        df, exp, oe, loc = call_loops(mat, chrom, lib)
        loop_tables.append(df)
        print("loops", chrom, lib, len(df), "%.1fs" % (time.time() - t0), flush=True)

        # TSS-anchored profiles for genes on this chromosome
        for gene, cfg in LOCI.items():
            if cfg["chrom"] != chrom:
                continue
            tss = cfg["tss"]; tb = (tss - 1) // BIN
            row = mat[tb, :].copy(); row[tb] = 0
            # anchor total: +/-2Mb, 80kb-2Mb
            lo = max(0, tb - 50); hi = min(mat.shape[0] - 1, tb + 50)
            total_anchor = 0.0
            for j in range(lo, hi + 1):
                d = abs(j - tb)
                if d < 2 or d > 50:
                    continue
                total_anchor += row[j]
            for rel in range(-30, 31):
                j = tb + rel
                if j < 0 or j >= mat.shape[0]:
                    continue
                d = abs(rel)
                if d == 0:
                    oev = np.nan; e = np.nan; frac = np.nan
                else:
                    e = exp[d]
                    oev = row[j] / e if e > 0 else np.nan
                    frac = row[j] / total_anchor * 1e6 if total_anchor > 0 else np.nan
                tss_profiles.append(dict(gene=gene, chrom=chrom, library=lib, tss=tss,
                                         tss_40kb_block=int(tb), rel_bin=int(rel),
                                         rel_kb=rel * 40, target_block=int(j),
                                         target_start=1 + j * BIN, target_end=(j + 1) * BIN,
                                         obs=int(row[j]), expected=(None if not np.isfinite(e) else round(e, 4)),
                                         oe=(None if not np.isfinite(oev) else round(oev, 3)),
                                         anchor_total_pm2mb=round(total_anchor, 1),
                                         anchor_fraction_ppm=(None if not np.isfinite(frac) else round(frac, 2))))
            # simple summary of TSS row
            tss_summary_rows.append(dict(gene=gene, chrom=chrom, library=lib, tss=tss, tss_40kb_block=int(tb),
                                         anchor_total_pm2mb=round(total_anchor, 1),
                                         anchor_total_0_2mb_all=(int(mat[tb, lo:hi + 1].sum()) if True else None)))

loops_df = pd.concat(loop_tables, ignore_index=True)
loops_df.to_csv(os.path.join(OUT, "candidate_loops_40kb.csv"), index=False)
prof_df = pd.DataFrame(tss_profiles)
prof_df.to_csv(os.path.join(OUT, "TSS_anchor_profiles_40kb.csv"), index=False)
tss_sum_df = pd.DataFrame(tss_summary_rows)
tss_sum_df.to_csv(os.path.join(OUT, "TSS_anchor_row_summary.csv"), index=False)

# loop counts summary
loop_summary = loops_df.groupby(["chrom", "library"]).size().reset_index(name="n_loops")
loop_summary.to_csv(os.path.join(OUT, "loop_count_summary_40kb.csv"), index=False)
print("\nLOOP COUNTS")
print(loop_summary.to_string(index=False))

# loop overlap across libraries (match anchors within 1 bin = 40 kb)
overlap_rows = []
for chrom in CHROMS:
    for a, b in [("Ncepi", "Carcinoma_1"), ("Ncepi", "Carcinoma_2"), ("Carcinoma_1", "Carcinoma_2")]:
        la = loops_df[(loops_df.chrom == chrom) & (loops_df.library == a)]
        lb = loops_df[(loops_df.chrom == chrom) & (loops_df.library == b)]
        used_b = set(); matched = 0
        for idx, ra in la.iterrows():
            hit = lb[(np.abs(lb.bin1 - ra.bin1) <= 1) & (np.abs(lb.bin2 - ra.bin2) <= 1)]
            hit = hit[~hit.index.isin(used_b)]
            if len(hit):
                # take closest
                dist = (hit.bin1 - ra.bin1).abs() + (hit.bin2 - ra.bin2).abs()
                j = hit.index[np.argmin(dist.values)]
                used_b.add(j); matched += 1
        union = len(la) + len(lb) - matched
        overlap_rows.append(dict(chrom=chrom, lib_a=a, lib_b=b, tol_kb=40,
                                 n_a=len(la), n_b=len(lb), n_matched=matched,
                                 frac_a_matched=(matched / len(la) if len(la) else np.nan),
                                 frac_b_matched=(matched / len(lb) if len(lb) else np.nan),
                                 jaccard=(matched / union if union else np.nan)))
overlap_df = pd.DataFrame(overlap_rows)
overlap_df.to_csv(os.path.join(OUT, "loop_overlap_40kb.csv"), index=False)
print("\nLOOP OVERLAP")
print(overlap_df.to_string(index=False))

# loops with TSS-block anchor
tss_loops = []
for gene, cfg in LOCI.items():
    chrom = cfg["chrom"]; tb = (cfg["tss"] - 1) // BIN
    sub = loops_df[(loops_df.chrom == chrom) &
                   ((loops_df.bin1 == tb) | (loops_df.bin2 == tb) |
                    (np.abs(loops_df.bin1 - tb) <= 1) | (np.abs(loops_df.bin2 - tb) <= 1))].copy()
    sub["gene"] = gene
    tss_loops.append(sub)
tss_loops_df = pd.concat(tss_loops, ignore_index=True) if tss_loops else pd.DataFrame()
tss_loops_df.to_csv(os.path.join(OUT, "candidate_TSS_anchored_loops_from_caller.csv"), index=False)
print("\nTSS-ANCHORED LOOPS FROM CALLER")
print(tss_loops_df.to_string(index=False))