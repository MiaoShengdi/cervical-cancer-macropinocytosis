# -*- coding: utf-8 -*-
"""Depth-matched sensitivity for GSE208654 spatial stage comparisons.
Downsample every spot with >=800 UMI to exactly 800 UMI (hypergeometric/binomial thinning),
recompute log1p(CP10K) expression and module scores.
"""
import os, gzip
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy import sparse

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v7_orthogonal"
RAW = os.path.join(ROOT, "data", "spatial", "raw")
RES = os.path.join(ROOT, "results")
MPFILE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v5_hic\inputs\MP110_genes.txt"
mp_genes = [x.strip().upper() for x in open(MPFILE, encoding="utf-8") if x.strip() and not x.startswith("#") and not x.startswith("MIR")]
SAMPLES = [("Normal","GSM6360689_N"),("HSIL","GSM6360690_HSIL"),("CSCC","GSM6360691_SCC"),("ADC","GSM6360692_ADC")]
D = 800
rng = np.random.default_rng(20261224)

rows = []
for stage, prefix in SAMPLES:
    feat = pd.read_csv(os.path.join(RAW, f"{prefix}.features.tsv.gz"), sep="\t", header=None, names=["ensembl","symbol","type"])
    syms = feat["symbol"].astype(str).str.upper().values
    first = {}
    for i,g in enumerate(syms):
        if g not in first: first[g] = i
    mat = mmread(gzip.open(os.path.join(RAW, f"{prefix}.matrix.mtx.gz"), "rb")).tocsr().T.tocsr()
    lib = np.asarray(mat.sum(axis=1)).ravel()
    keep = lib >= D
    mat = mat[keep]; lib = lib[keep]
    # binomial thinning per nonzero entry
    coo = mat.tocoo()
    p = D / np.maximum(lib, 1)
    newdata = rng.binomial(coo.data.astype(int), p[coo.row])
    dmat = sparse.csr_matrix((newdata, (coo.row, coo.col)), shape=mat.shape)
    dmat.eliminate_zeros()
    # log1p CP10K
    slog = dmat * (1e4 / D)
    slog.data = np.log1p(slog.data)
    def meanz(idxs):
        sub = slog[:, idxs].toarray().astype(np.float32)
        z = (sub - sub.mean(0, keepdims=True)) / (sub.std(0, keepdims=True) + 1e-8)
        return z.mean(1), sub.mean(1)
    mp_idx = [first[g] for g in mp_genes if g in first]
    mpz, mpraw = meanz(mp_idx)
    row = {"stage": stage, "n_spots_dm": int(keep.sum()), "pct_spots_kept": 100*keep.mean()}
    for g in ["ITGB1","ARPC1B","ACTR2"]:
        v = slog[:, first[g]].toarray().ravel()
        row[g + "_mean_logexpr_dm"] = float(v.mean())
        row[g + "_pct_pos_dm"] = float((dmat[:, first[g]].toarray().ravel() > 0).mean()*100)
    row["MPscore_mean_raw_dm"] = float(mpraw.mean())
    rows.append(row)
    print(stage, row)

out = pd.DataFrame(rows)
out.to_csv(os.path.join(RES, "spatial_depth_matched_sensitivity.csv"), index=False, encoding="utf-8-sig")
print(out.to_string(index=False))