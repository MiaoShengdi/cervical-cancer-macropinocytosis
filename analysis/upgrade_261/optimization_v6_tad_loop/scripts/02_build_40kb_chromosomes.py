# -*- coding: utf-8 -*-
"""
v6 TAD/loop step 2:
Build full-chromosome 40 kb contact matrices (chr2, chr7, chr10) for
Carcinoma*-1, Carcinoma*-2 (3 runs merged), and Ncepi by aggregating
the 4 kb sparse DLO Hi-C matrices (10 x 10 bins -> 40 kb bins).
Note: source folder named "40KB", but BinSize + file suffix (0.004M) show 4 kb bins.
"""
import os, glob, time
import numpy as np

ROOT = r"G:\文件夹归档\2025-2026医创赛-大创课题：增强子变异 rs11107865调控可成药基因NR2C1表达及调节宫颈鳞状细胞癌进展的机制研究\7.DLO Hi-C分析结果\DLO Hi-C TOOL"
OUT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v6_tad_loop\results\chrom40kb"
os.makedirs(OUT, exist_ok=True)

RUNS = [
    ("CRR045288", "Carcinoma_1", os.path.join(ROOT, "CRX040577-CRR045288", "40KB", "04.CreateMatrix", "40000")),
    ("CRR045289", "Carcinoma_2", os.path.join(ROOT, "CRX040576", "CRR045289", "40kb", "04.CreateMatrix", "40000")),
    ("CRR045290", "Carcinoma_2", os.path.join(ROOT, "CRX040576", "CRR045290", "40kb", "04.CreateMatrix", "40000")),
    ("CRR045291", "Carcinoma_2", os.path.join(ROOT, "CRX040576", "CRR045291", "40kb")),
    ("CRR045292", "Ncepi", os.path.join(ROOT, "CRX040578-CRR045292", "40kb", "04.CreateMatrix", "40000")),
]
LIBS = ["Ncepi", "Carcinoma_1", "Carcinoma_2"]
CHROMS = ["chr2", "chr7", "chr10"]
BIN4 = 4000
BIN40 = 40000
AGG = 10

def find_file(run_dir, chrom, suffix):
    fs = glob.glob(os.path.join(run_dir, "*.%s_0.004M.%s" % (chrom, suffix)))
    if len(fs) != 1:
        raise RuntimeError("not unique/missing %s %s: %s" % (run_dir, chrom, fs))
    return fs[0]

meta_rows = []
for chrom in CHROMS:
    # bin count from BinSize
    bs = find_file(RUNS[0][2], chrom, "matrix.BinSize")
    parts = open(bs).read().strip().split()
    n4 = int(parts[-1])
    nb = int(np.ceil(n4 / AGG))
    print("\n== %s: n4kb=%d n40kb=%d" % (chrom, n4, nb), flush=True)
    for lib in LIBS:
        t0 = time.time()
        mat = np.zeros((nb, nb), dtype=np.float32)
        run_list = [(acc, d) for acc, l, d in RUNS if l == lib]
        for acc, d in run_list:
            sp = find_file(d, chrom, "sparse.matrix")
            nlines = 0; kept = 0
            with open(sp, "r") as f:
                for line in f:
                    a = line.split()
                    if len(a) < 3:
                        continue
                    r = int(a[0]) - 1
                    c = int(a[1]) - 1
                    if r > c:
                        continue
                    br = r // AGG; bc = c // AGG
                    v = float(a[2])
                    mat[br, bc] += v
                    if br != bc:
                        mat[bc, br] += v
                    nlines += 1
                    kept += 1
            print("  %s %s: %d upper-tri sparse lines processed" % (chrom, lib, kept), flush=True)
        upper = np.triu(mat, k=0)
        total = float(upper.sum()); diag = float(np.trace(mat))
        out = os.path.join(OUT, "%s_%s_40kb.npz" % (chrom, lib))
        np.savez(out, mat=mat)
        print("  %s %s: total upper counts %.0f, diag %.0f, max %.0f, %.1fs" % (chrom, lib, total, diag, float(mat.max()), time.time() - t0), flush=True)
        meta_rows.append(dict(chrom=chrom, library=lib, runs=";".join([a for a, _ in run_list]),
                              n_4kb_bins=n4, n_40kb_bins=nb, bin_size_bp=BIN40,
                              total_upper_counts=total, diagonal_counts=diag,
                              max_value=float(mat.max())))

with open(os.path.join(OUT, "chrom40kb_manifest.csv"), "w", encoding="utf-8") as fo:
    keys = list(meta_rows[0].keys())
    fo.write(",".join(keys) + "\n")
    for r in meta_rows:
        fo.write(",".join(str(r[k]) for k in keys) + "\n")
print("DONE")