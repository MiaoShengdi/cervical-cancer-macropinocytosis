# -*- coding: utf-8 -*-
"""
v6 TAD/loop step 4b: depth-matched loop-caller sensitivity.
Binomial-thin Carcinoma*-1 and Carcinoma*-2 40 kb matrices to the Ncepi total
upper-triangle count for each chromosome, then repeat the same exploratory
loop caller and overlap analysis. Purpose: test whether apparent differences in
loop counts / overlap are driven by sequencing depth.
"""
import os, time
import numpy as np
import pandas as pd
from scipy.ndimage import maximum_filter, uniform_filter

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v6_tad_loop"
IN = os.path.join(BASE, "results", "chrom40kb")
OUT = os.path.join(BASE, "results", "loops")
CHROMS = ["chr2", "chr7", "chr10"]
LIBS = ["Ncepi", "Carcinoma_1", "Carcinoma_2"]
BIN = 40000
rng = np.random.default_rng(20261224)

def expected_by_distance(mat):
    nb = mat.shape[0]
    exp = np.zeros(nb, dtype=np.float64)
    for d in range(1, nb):
        exp[d] = np.diag(mat, d).mean()
    return exp

def call_loops(mat, min_obs=12, min_oe=2.0, min_loc=1.5, dmin=2, dmax=50):
    mat = mat.astype(np.float64)
    nb = mat.shape[0]
    exp = expected_by_distance(mat)
    oe = np.zeros_like(mat, dtype=np.float32)
    for d in range(1, nb):
        mu = exp[d]
        if mu <= 0:
            continue
        vals = np.diag(mat, d)
        v = (vals / mu).astype(np.float32)
        idx = np.arange(nb - d)
        oe[idx, idx + d] = v; oe[idx + d, idx] = v
    maxf = maximum_filter(oe, size=5, mode="constant")
    s9 = uniform_filter(mat, size=9, mode="constant") * 81.0
    s3 = uniform_filter(mat, size=3, mode="constant") * 9.0
    bg = np.maximum((s9 - s3) / 72.0, 0.05)
    loc = mat / bg
    dist_mask = np.zeros_like(mat, dtype=bool)
    for d in range(dmin, dmax + 1):
        idx = np.arange(nb - d)
        dist_mask[idx, idx + d] = True
    cand = dist_mask & (mat >= min_obs) & (oe >= min_oe) & (loc >= min_loc) & (oe >= maxf - 1e-10)
    ys, xs = np.where(np.triu(cand, k=1))
    order = np.argsort(-oe[ys, xs])
    ys = ys[order]; xs = xs[order]
    kept = []
    ky = []; kx = []
    for y, x in zip(ys, xs):
        ok = True
        for a, b in zip(ky, kx):
            if max(abs(int(y) - a), abs(int(x) - b)) <= 2:
                ok = False; break
        if ok:
            kept.append((int(y), int(x))); ky.append(int(y)); kx.append(int(x))
    return kept

def thin_matrix(mat, p):
    nb = mat.shape[0]
    out = np.zeros((nb, nb), dtype=np.float32)
    for i in range(nb):
        v = rng.binomial(mat[i, i:].astype(np.int64), p).astype(np.float32)
        out[i, i:] = v
        out[i:, i] = v
    return out

summary = []
rows_for_overlap = []
for chrom in CHROMS:
    raw = {}
    for lib in LIBS:
        raw[lib] = np.load(os.path.join(IN, "%s_%s_40kb.npz" % (chrom, lib)))["mat"].astype(np.float32)
    total = {lib: float(np.triu(raw[lib], k=0).sum()) for lib in LIBS}
    loops = {}
    loops["Ncepi"] = call_loops(raw["Ncepi"])
    summary.append(dict(chrom=chrom, library="Ncepi", analysis="depth_matched", total_counts=total["Ncepi"],
                        thinning_fraction=1.0, n_loops=len(loops["Ncepi"])))
    for lib in ["Carcinoma_1", "Carcinoma_2"]:
        p = total["Ncepi"] / total[lib]
        t0 = time.time()
        th = thin_matrix(raw[lib], p)
        thr_total = float(np.triu(th, k=0).sum())
        loops[lib] = call_loops(th)
        summary.append(dict(chrom=chrom, library=lib, analysis="depth_matched",
                            total_counts=total[lib], thinning_fraction=round(p, 4),
                            total_counts_after_thinning=round(thr_total, 0),
                            n_loops=len(loops[lib])))
        print("depth-matched", chrom, lib, "p %.3f" % p, "loops", len(loops[lib]), "%.1fs" % (time.time() - t0), flush=True)
    for a, b in [("Ncepi", "Carcinoma_1"), ("Ncepi", "Carcinoma_2"), ("Carcinoma_1", "Carcinoma_2")]:
        la = set(loops[a]); lb = set(loops[b])
        # exact-bin matching for speed; also tolerance 1 bin
        matched = 0; used = set()
        for (i, j) in la:
            hit = None
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    if (i + di, j + dj) in lb and (i + di, j + dj) not in used:
                        hit = (i + di, j + dj); break
                if hit: break
            if hit:
                used.add(hit); matched += 1
        union = len(la) + len(lb) - matched
        rows_for_overlap.append(dict(chrom=chrom, lib_a=a, lib_b=b, tol_kb=40,
                                     n_a=len(la), n_b=len(lb), n_matched=matched,
                                     frac_a_matched=(matched / len(la) if la else np.nan),
                                     frac_b_matched=(matched / len(lb) if lb else np.nan),
                                     jaccard=(matched / union if union else np.nan)))

pd.DataFrame(summary).to_csv(os.path.join(OUT, "depth_matched_loop_count_summary.csv"), index=False)
pd.DataFrame(rows_for_overlap).to_csv(os.path.join(OUT, "depth_matched_loop_overlap.csv"), index=False)
print(pd.DataFrame(summary).to_string(index=False))
print(pd.DataFrame(rows_for_overlap).to_string(index=False))