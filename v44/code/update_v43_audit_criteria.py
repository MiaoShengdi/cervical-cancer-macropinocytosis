# -*- coding: utf-8 -*-
"""Update v42_nine_gene_audit.csv verdict text to the v43 criterion (iii) definition.

Criterion (iii) is the independent GSE44001 adjusted DFS association only.
Single-section spatial estimates remain descriptive and are not criterion inputs.
"""
import os
import pandas as pd

ST = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v43_high_density\source_tables"
P = os.path.join(ST, "v42_nine_gene_audit.csv")
V = {
    "GSK3B": "Passes (i) and (ii, nominal ADC); fails (iii) because GSE44001 adjusted DFS was null (P = 0.73); descriptive restricted spatial estimates did not support a positive signal; not validated.",
    "ARPC1B": "Fails (i) because GSE6473 is directionally opposite despite platform/LOO significance; fails (ii) (extended P = 0.099) and (iii) (GSE44001 adjusted DFS P = 0.156); descriptive spatial estimates were negative, although harmonic CIs included zero; not validated.",
    "PIK3CA": "Passes (i) narrowly (platform P = 0.028; LOO max P = 0.030) but fails (ii) (extended P = 0.073) and (iii) (GSE44001 adjusted DFS null); positive restricted spatial point estimates were descriptive only; not validated.",
    "ITGB1": "Fails (i) (GPL6244 added as fourth cohort, P = 0.118; LOO max P = 0.076), (ii) (extended P = 0.132) and (iii) (GSE44001 adjusted DFS P = 0.934); descriptive spatial estimates were negative; TCGA-CSCC OS association only; not validated.",
    "SLC38A7": "Fails (i) (LOO max P = 0.170), (ii) (extended P = 0.563) and (iii) (GSE44001 adjusted DFS null); descriptive restricted spatial estimates were negative; TCGA-CSCC OS nominal only; not validated.",
    "ARPC5": "Passes (i) and (ii, nominal ADC); fails (iii) because GSE44001 adjusted DFS was null; descriptive spatial direction was scheme-dependent (positive in restricted deciles, negative in full-section WLS); not validated.",
    "PARD6B": "Fails (i) (k = 2; GPL6244 sensitivity P = 0.216 with direction reversal); (ii) not testable (no probe in discovery ADC cohorts); passes (iii) via GSE44001 adjusted DFS (HR 1.552, P = 0.00098), with consistent positive restricted-support spatial estimates that were not criterion inputs; non-validated hypothesis.",
    "CTNNB1": "Passes (i); fails (ii) (extended P = 0.329) and (iii) (GSE44001 adjusted DFS P = 0.160); descriptive restricted spatial estimates were negative; not validated.",
    "DHODH": "Fails (i) narrowly (LOO max P = 0.051), (ii) (extended P = 0.088) and (iii) (GSE44001 adjusted DFS null); descriptive spatial estimates were null; not validated.",
    "ACTR2": "Fails all criteria; negative worked example. (i) primary P = 0.709, platform P = 0.027, LOO 0.049-0.642; (ii) extended P = 0.149, discovery P = 0.014; (iii) GSE44001 adjusted DFS null; descriptive spatial estimates were negative or near zero.",
}

d = pd.read_csv(P)
assert set(d["gene"]) == set(V) - {"ACTR2"}, set(d["gene"])
for i, g in enumerate(d["gene"]):
    d.loc[i, "verdict"] = V[g]
d.to_csv(P, index=False)
print(d[["gene", "criterion_i", "criterion_ii", "criterion_iii"]].to_string(index=False))