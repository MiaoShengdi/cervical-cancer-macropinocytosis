# -*- coding: utf-8 -*-
"""
v6 TAD/loop step 1:
Extract 4 kb-resolution DLO Hi-C sub-matrices around the three candidate genes
(ITGB1 chr10, ARPC1B chr7, ACTR2 chr2) from the sparse matrices of five runs.
Output: symmetric float32 matrices (npz) per locus x library.
Source file name says "40KB" but BinSize files and matrix dimensions show 4 kb bins
(chr10: 33,884 bins; 33,884 * 4 kb = 135.5 Mb; file suffix 0.004M = 0.004 Mb = 4 kb).
"""
import os, glob, json, time
import numpy as np

ROOT = r"G:\文件夹归档\2025-2026医创赛-大创课题：增强子变异 rs11107865调控可成药基因NR2C1表达及调节宫颈鳞状细胞癌进展的机制研究\7.DLO Hi-C分析结果\DLO Hi-C TOOL"
OUT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v6_tad_loop\results\matrices"

RUNS = [
    ("CRR045288", "Carcinoma_1", os.path.join(ROOT, "CRX040577-CRR045288", "40KB", "04.CreateMatrix", "40000")),
    ("CRR045289", "Carcinoma_2", os.path.join(ROOT, "CRX040576", "CRR045289", "40kb", "04.CreateMatrix", "40000")),
    ("CRR045290", "Carcinoma_2", os.path.join(ROOT, "CRX040576", "CRR045290", "40kb", "04.CreateMatrix", "40000")),
    ("CRR045291", "Carcinoma_2", os.path.join(ROOT, "CRX040576", "CRR045291", "40kb")),
    ("CRR045292", "Ncepi", os.path.join(ROOT, "CRX040578-CRR045292", "40kb", "04.CreateMatrix", "40000")),
]
LIBS = ["Ncepi", "Carcinoma_1", "Carcinoma_2"]

LOCI = {
    "ITGB1":  {"chrom": "chr10", "tss": 33247158, "strand": "-"},
    "ARPC1B": {"chrom": "chr7",  "tss": 98972352, "strand": "+"},
    "ACTR2":  {"chrom": "chr2",  "tss": 65454828, "strand": "+"},
}

BIN = 4000
HALF_BINS = 1250  # +/- 5 Mb

def find_sparse(run_dir, chrom):
    fs = glob.glob(os.path.join(run_dir, "*.%s_0.004M.sparse.matrix" % chrom))
    if len(fs) != 1:
        raise RuntimeError("sparse file not unique for %s %s: %s" % (run_dir, chrom, fs))
    return fs[0]

def n_bins(run_dir, chrom):
    bs = glob.glob(os.path.join(run_dir, "*.%s_0.004M.matrix.BinSize" % chrom))
    if len(bs) != 1:
        raise RuntimeError("BinSize not unique for %s %s" % (run_dir, chrom))
    parts = open(bs[0]).read().strip().split()
    return int(parts[-1])

meta = []
for gene, cfg in LOCI.items():
    chrom = cfg["chrom"]; tss = cfg["tss"]
    tss_bin = (tss - 1) // BIN
    ref_dir = RUNS[0][2]
    nb = n_bins(ref_dir, chrom)
    start = max(0, tss_bin - HALF_BINS)
    end = min(nb - 1, tss_bin + HALF_BINS)
    n = end - start + 1
    for lib in LIBS:
        t0 = time.time()
        mat = np.zeros((n, n), dtype=np.float32)
        run_list = [(acc, d) for acc, l, d in RUNS if l == lib]
        for acc, d in run_list:
            sp = find_sparse(d, chrom)
            nlines = 0; kept = 0
            with open(sp, "r") as f:
                for line in f:
                    a = line.split()
                    if len(a) < 3:
                        continue
                    nlines += 1
                    r = int(a[0]) - 1
                    if r < start or r > end:
                        continue
                    c = int(a[1]) - 1
                    if c < start or c > end or r > c:
                        continue
                    v = float(a[2])
                    i = r - start; j = c - start
                    mat[i, j] += v
                    if i != j:
                        mat[j, i] += v
                    kept += 1
            print("%s %s %s: read %d lines, kept %d upper-tri entries" % (gene, lib, acc, nlines, kept), flush=True)
        out_npz = os.path.join(OUT, "%s_%s_4kb.npz" % (gene, lib))
        np.savez_compressed(out_npz, mat=mat)
        upper = np.triu(mat, k=0)
        total = float(upper.sum())
        diag = float(np.trace(mat))
        nz = int((upper != 0).sum())
        print("%s %s: matrix %dx%d, total upper counts %.0f, diag %.0f, nnz_upper %d (%.2f%%), max %.0f, %.1fs" %
              (gene, lib, n, n, total, diag, nz, 100.0 * nz / (n * (n + 1) / 2.0), float(mat.max()), time.time() - t0), flush=True)
        meta.append(dict(gene=gene, chrom=chrom, tss=tss, strand=cfg["strand"], library=lib,
                         runs=";".join([a for a, _ in run_list]),
                         n_bins=n, start_bin_index_0based=start, end_bin_index_0based=end,
                         window_start=start * BIN + 1, window_end=(end + 1) * BIN,
                         center_bin_index_0based=tss_bin, center_bin_start=tss_bin * BIN + 1,
                         center_bin_end=(tss_bin + 1) * BIN,
                         total_upper_counts=total, diagonal_counts=diag,
                         nnz_upper=nz, max_value=float(mat.max()),
                         resolution_bp=BIN))

with open(os.path.join(OUT, "matrix_manifest_4kb_windows.csv"), "w", encoding="utf-8") as fo:
    keys = list(meta[0].keys())
    fo.write(",".join(keys) + "\n")
    for row in meta:
        fo.write(",".join(str(row[k]) for k in keys) + "\n")
print("DONE; wrote", len(meta), "matrices")