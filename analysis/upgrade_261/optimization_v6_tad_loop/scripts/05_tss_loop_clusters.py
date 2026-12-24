# -*- coding: utf-8 -*-
"""
v6 TAD/loop step 5:
Cross-library robust TSS-anchored contact clusters at 40 kb.
A bin is "robust" if obs >= 10 AND O/E >= 2.0 in all three libraries
(Ncepi, Carcinoma*-1, Carcinoma*-2), distance 80 kb - 1 Mb from TSS.
Robust bins separated by <= 1 non-robust bin are merged into a cluster.
For every cluster, contact fraction per million TSS-anchor contacts (80 kb-2 Mb)
and O/E are quantified per library; carcinoma vs Ncepi ratios and Fisher tests
are descriptive (single library per group, no biological replicate).
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, pearsonr, spearmanr

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v6_tad_loop"
IN = os.path.join(BASE, "results", "loops")
OUT = IN
prof = pd.read_csv(os.path.join(IN, "TSS_anchor_profiles_40kb.csv"))
LIBS = ["Ncepi", "Carcinoma_1", "Carcinoma_2"]

# 1) profile correlations +/- 1 Mb
corr_rows = []
for gene in ["ITGB1", "ARPC1B", "ACTR2"]:
    sub = prof[(prof.gene == gene) & (prof.rel_bin.abs() >= 2) & (prof.rel_bin.abs() <= 25)]
    p_oe = sub.pivot(index="rel_bin", columns="library", values="oe")
    for a, b in [("Ncepi", "Carcinoma_1"), ("Ncepi", "Carcinoma_2"), ("Carcinoma_1", "Carcinoma_2")]:
        x = p_oe[a]; y = p_oe[b]
        corr_rows.append(dict(gene=gene, lib_a=a, lib_b=b, n_bins=int(x.notna().sum()),
                              pearson_r=pearsonr(x, y)[0], spearman_rho=spearmanr(x, y)[0]))
pd.DataFrame(corr_rows).to_csv(os.path.join(OUT, "TSS_anchor_profile_correlation.csv"), index=False)

# 2) robust clusters and quantification
cluster_rows = []
for gene in ["ITGB1", "ARPC1B", "ACTR2"]:
    sub = prof[(prof.gene == gene) & (prof.rel_bin.abs() >= 2) & (prof.rel_bin.abs() <= 25)].copy()
    p_obs = sub.pivot(index="rel_bin", columns="library", values="obs")
    p_oe = sub.pivot(index="rel_bin", columns="library", values="oe")
    p_exp = sub.pivot(index="rel_bin", columns="library", values="expected")
    p_tot = sub.pivot(index="rel_bin", columns="library", values="anchor_total_pm2mb")
    robust_bins = sorted(list(p_obs.index[
        (p_obs[LIBS] >= 10).all(axis=1) & (p_oe[LIBS] >= 2.0).all(axis=1)
    ]))
    # cluster robust bins allowing gap <= 1
    clusters = []
    for b in robust_bins:
        if clusters and b - clusters[-1][-1] <= 2:
            clusters[-1].append(b)
        else:
            clusters.append([b])
    cid = 0
    for cl in clusters:
        cid += 1
        lo, hi = min(cl), max(cl)
        # peak bin = max mean OE among cluster bins
        peak_bin = max(cl, key=lambda b: p_oe.loc[b, LIBS].mean())
        # target interval
        first = sub[sub.rel_bin == lo].iloc[0]
        last = sub[sub.rel_bin == hi].iloc[0]
        # per library quantification: sum obs over cluster bins, sum expected
        vals = {}
        mean_oe = float(p_oe.loc[cl, LIBS].mean().mean())
        for lib in LIBS:
            obs_reg = float(p_obs.loc[cl, lib].sum())
            exp_reg = float(p_exp.loc[cl, lib].sum())
            tot = float(p_tot.loc[cl, lib].dropna().iloc[0])
            frac_ppm = obs_reg / tot * 1e6 if tot > 0 else np.nan
            vals[lib] = dict(obs_region=obs_reg, expected_region=exp_reg,
                             oe_region=(obs_reg / exp_reg if exp_reg > 0 else np.nan),
                             anchor_total=round(tot, 1), contact_ppm=round(frac_ppm, 2))
        row = dict(gene=gene, cluster_id=cid, rel_bin_start=int(lo), rel_bin_end=int(hi),
                   rel_kb_start=int(lo * 40), rel_kb_end=int(hi * 40),
                   target_start=int(first.target_start), target_end=int(last.target_end),
                   width_kb=int((hi - lo + 1) * 40), peak_rel_bin=int(peak_bin),
                   peak_rel_kb=int(peak_bin * 40), n_robust_bins=len(cl),
                   mean_oe_cluster=round(mean_oe, 2))
        for lib in LIBS:
            for k, v in vals[lib].items():
                row["%s_%s" % (lib, k)] = v
        # carcinoma vs Ncepi ratios and Fisher tests (descriptive)
        for carc in ["Carcinoma_1", "Carcinoma_2"]:
            o_c = int(vals[carc]["obs_region"]); t_c = int(round(vals[carc]["anchor_total"]))
            o_n = int(vals["Ncepi"]["obs_region"]); t_n = int(round(vals["Ncepi"]["anchor_total"]))
            ratio = (o_c / t_c) / (o_n / t_n) if o_n > 0 and t_n > 0 and t_c > 0 else np.nan
            _, p = fisher_exact([[o_c, max(t_c - o_c, 0)], [o_n, max(t_n - o_n, 0)]])
            row["%s_vs_Ncepi_fold" % carc] = round(ratio, 2) if np.isfinite(ratio) else np.nan
            row["%s_vs_Ncepi_fisher_p" % carc] = p
        cluster_rows.append(row)

cl_df = pd.DataFrame(cluster_rows)
# BH FDR for Fisher p values
pcols = ["Carcinoma_1_vs_Ncepi_fisher_p", "Carcinoma_2_vs_Ncepi_fisher_p"]
for pc in pcols:
    p = cl_df[pc].values
    order = np.argsort(p)
    q = np.empty_like(p)
    n = len(p)
    prev = 1.0
    for rank in range(n - 1, -1, -1):
        idx = order[rank]
        val = min(prev, p[idx] * n / (rank + 1))
        q[idx] = val; prev = val
    cl_df[pc.replace("fisher_p", "fdr")] = q
cl_df.to_csv(os.path.join(OUT, "TSS_anchor_robust_clusters.csv"), index=False)

print("ROBUST CLUSTERS")
print(cl_df[["gene", "cluster_id", "rel_kb_start", "rel_kb_end", "target_start", "target_end",
              "width_kb", "peak_rel_kb", "mean_oe_cluster",
              "Ncepi_obs_region", "Carcinoma_1_obs_region", "Carcinoma_2_obs_region",
              "Ncepi_contact_ppm", "Carcinoma_1_contact_ppm", "Carcinoma_2_contact_ppm",
              "Carcinoma_1_vs_Ncepi_fold", "Carcinoma_2_vs_Ncepi_fold",
              "Carcinoma_1_vs_Ncepi_fdr", "Carcinoma_2_vs_Ncepi_fdr"]].to_string(index=False))
print("\nPROFILE CORR")
print(pd.DataFrame(corr_rows).to_string(index=False))