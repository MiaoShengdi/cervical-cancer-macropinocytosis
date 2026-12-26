# -*- coding: utf-8 -*-
"""v39 simulation benchmark of marker-constrained NNLS used for the external reference."""
import os
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.optimize import nnls
from scipy.stats import spearmanr, pearsonr

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
V8 = os.path.join(BASE, "optimization_v8_public_validation")
IND = os.path.join(V8, "results", "spatial_independent_validation")
OUT = os.path.join(BASE, r"08_manuscript\v39_high_density\source_tables")
TYPES = ['B/Plasma', 'Endothelial', 'Fibroblast', 'Macrophage', 'Mast', 'Neutrophil', 'SMC', 'T cell', 'Epithelial']

ref = pd.read_csv(os.path.join(V8, "results", "spatial_external_ref", "external_ref_pseudobulk.csv.gz"), index_col=0)
mk = pd.read_csv(os.path.join(V8, "results", "spatial_external_ref_filtered", "external_ref_filtered_markers.csv"))
markers = sorted(set(mk["gene"].astype(str)))
sel_genes = set(x.strip() for x in open(os.path.join(IND, "ind_selected_genes.txt")) if x.strip())
ext_genes = set(x.strip() for x in open(os.path.join(IND, "ind_external_marker_genes.txt")) if x.strip())
usable = sel_genes | ext_genes
markers = [g for g in markers if g in ref.index and g in usable]
S = ref.loc[markers, TYPES].values.astype(float)          # log1p(CP10K)-like pseudobulk
lin = np.expm1(np.clip(S, 0, None))                      # linear relative abundance
lin[lin < 0] = 0
gene_max = lin.max(axis=1)
keep = gene_max > 0
lin = lin[keep, :]
markers = [g for g, k in zip(markers, keep) if k]
S = S[keep, :]
scale = S.max(axis=1)
scale[scale < 1e-6] = 1.0
S_scaled = S / scale[:, None]

# empirical marker-library sizes from the independent object
em = mmread(os.path.join(IND, "ind_external_marker_counts.mtx")).tocsr()
lib_emp = np.asarray(em.sum(axis=0)).ravel().astype(float)
lib_emp = lib_emp[lib_emp > 0]
rng = np.random.default_rng(20261225)
n_sim = 1000
weights = rng.dirichlet(np.full(len(TYPES), 0.35), size=n_sim)   # sparse tissue-like mixtures
libs = rng.choice(lib_emp, size=n_sim, replace=True)

props_hat = np.zeros((n_sim, len(TYPES)), dtype=float)
for i in range(n_sim):
    mu = lin @ weights[i]
    mu = np.clip(mu, 0, None)
    if mu.sum() <= 0:
        props_hat[i] = np.ones(len(TYPES)) / len(TYPES)
        continue
    p = mu / mu.sum()
    counts = rng.multinomial(int(max(libs[i], 1)), p)
    x = np.log1p(counts / max(int(libs[i]), 1) * 10000.0)
    y = x / scale
    w, _ = nnls(S_scaled, y)
    s = w.sum()
    props_hat[i] = w / s if s > 1e-9 else np.ones(len(TYPES)) / len(TYPES)

rows = []
for j, t in enumerate(TYPES):
    true = weights[:, j]; est = props_hat[:, j]
    pr = pearsonr(true, est)[0] if np.std(true) > 0 and np.std(est) > 0 else np.nan
    sr = spearmanr(true, est)[0] if np.std(true) > 0 and np.std(est) > 0 else np.nan
    rows.append(dict(compartment=t, n_simulated_spots=n_sim,
                     pearson_r=float(pr), spearman_rho=float(sr),
                     mae=float(np.mean(np.abs(est - true))),
                     rmse=float(np.sqrt(np.mean((est - true) ** 2))),
                     mean_bias=float(np.mean(est - true))))
bench = pd.DataFrame(rows)
bench.to_csv(os.path.join(OUT, "v39_NNLS_simulation_benchmark.csv"), index=False)
tvd = 0.5 * np.sum(np.abs(props_hat - weights), axis=1)
summary = dict(n_sim=n_sim, n_markers=len(markers), mean_tvd=float(tvd.mean()),
               median_tvd=float(np.median(tvd)), p95_tvd=float(np.percentile(tvd, 95)),
               min_pearson=float(bench.pearson_r.min()), max_pearson=float(bench.pearson_r.max()),
               mean_pearson=float(bench.pearson_r.mean()), mean_mae=float(bench.mae.mean()))
pd.DataFrame([summary]).to_csv(os.path.join(OUT, "v39_NNLS_simulation_summary.csv"), index=False)
print(bench.round(3).to_string(index=False))
print(summary)