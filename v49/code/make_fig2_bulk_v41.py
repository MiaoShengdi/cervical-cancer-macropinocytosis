# -*- coding: utf-8 -*-
import os, pandas as pd
ST = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v41_high_density\source_tables"
a = pd.read_csv(os.path.join(ST, "v41_tcga_9genes_scc_marker_correlations.csv"))
a = a[a.gene.isin(["ITGB1", "ARPC1B"])].copy()
b = pd.read_csv(os.path.join(ST, "v41_tcga_actr2_scc_marker_correlations.csv"))
# BH within the nine ACTR2 compartment tests (scipy 1.4 lacks false_discovery_control)
pv = b.p.values.astype(float); order = pv.argsort(); n = len(pv); q = [0.0] * n; prev = 1.0
for rank, idx in enumerate(order[::-1], start=1):
    prev = min(prev, pv[idx] * n / (n - rank + 1)); q[idx] = prev
b["fdr"] = q
b.to_csv(os.path.join(ST, "v41_tcga_actr2_scc_marker_correlations.csv"), index=False)
d = pd.concat([a.rename(columns={"gene": "feature"}), b.rename(columns={"gene": "feature"})], ignore_index=True)
out = d[["feature", "compartment", "rho", "fdr", "histology", "p", "n"]].rename(columns={"rho": "spearman_rho"})
out.to_csv(os.path.join(ST, "v41_TCGA_bulk_marker_candidate_correlations_n250.csv"), index=False)
print(out.to_string(index=False))