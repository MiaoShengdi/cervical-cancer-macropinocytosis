# -*- coding: utf-8 -*-
"""v6 supplementary: candidate-locus TAD boundary robustness across insulating windows (w=8/10/12 bins, 320/400/480 kb)."""
import os
import numpy as np
import pandas as pd
from scipy.signal import find_peaks

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v6_tad_loop"
IN = os.path.join(BASE, "results", "chrom40kb")
OUT = os.path.join(BASE, "results", "tad")
CH = {"ITGB1": ("chr10", 33247158), "ARPC1B": ("chr7", 98972352), "ACTR2": ("chr2", 65454828)}
LIBS = ["Ncepi", "Carcinoma_1", "Carcinoma_2"]
BIN = 40000
rows = []
for gene, (chrom, tss) in CH.items():
    tb = (tss - 1) // BIN
    for lib in LIBS:
        m = np.load(os.path.join(IN, "%s_%s_40kb.npz" % (chrom, lib)))["mat"].astype(float)
        nb = m.shape[0]
        for w in [8, 10, 12]:
            ins = np.full(nb, np.nan)
            for i in range(w, nb - w):
                ins[i] = m[i - w:i, i:i + w].sum()
            valid = np.isfinite(ins) & (ins > 0)
            med = np.median(ins[valid])
            score = np.full(nb, np.nan); score[valid] = np.log2(ins[valid] / med)
            pk, _ = find_peaks(-np.where(np.isfinite(score), score, 0), prominence=0.2, distance=3)
            for p in pk:
                if np.isfinite(score[p]) and -3 < score[p] < -0.3 and abs(p - tb) <= 50:
                    rows.append(dict(gene=gene, chrom=chrom, library=lib, window_kb=w * 40,
                                     boundary_pos=1 + int(p) * BIN, rel_tss_kb=round((1 + int(p) * BIN - tss) / 1000.0, 1),
                                     log2_insulation=round(float(score[p]), 3)))
df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "candidate_boundary_sensitivity_w8_10_12.csv"), index=False)
df.to_csv(os.path.join(BASE, "06_integration", "tables", "TAD_v6_candidate_boundary_sensitivity.csv"), index=False)
print(df[df.window_kb == 400].to_string(index=False))