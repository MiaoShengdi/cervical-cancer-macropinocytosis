# -*- coding: utf-8 -*-
"""Extract nine screen-positive genes from GSE44001 series matrix (GPL14951, log2 DASL)."""
import os, gzip, csv
import numpy as np
import pandas as pd

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
DATA = os.path.join(BASE, "optimization_v8_public_validation", "data", "GSE44001")
ST = os.path.join(BASE, "08_manuscript", "v41_high_density", "source_tables")
genes = ["GSK3B", "ARPC1B", "PIK3CA", "ITGB1", "SLC38A7", "ARPC5", "PARD6B", "CTNNB1", "DHODH", "ACTR2"]
pm = pd.read_csv(os.path.join(BASE, "optimization_v8_public_validation", "results", "state_signature_validation", "GPL14951_probe_symbol.csv"))
pm = pm[pm.symbol.isin(genes)].drop_duplicates()
probes = set(pm.probe)
print(pm.groupby("symbol").size())
sf = os.path.join(DATA, "GSE44001_series_matrix.txt.gz")
with gzip.open(sf, "rt", errors="ignore") as f:
    for line in f:
        if line.startswith('"ID_REF"'):
            header = [x.strip('"') for x in line.rstrip("\n").split("\t")]
            break
    samps = header[1:]
    rows = []
    for line in f:
        if line.startswith("!"):
            break
        parts = line.rstrip("\n").split("\t")
        pid = parts[0].strip('"')
        if pid in probes:
            rows.append((pid, [float(x) if x not in ("", "NA", "null") else np.nan for x in parts[1:]]))
print("matched probes:", len(rows), "samples:", len(samps))
df = pd.DataFrame({pid: vals for pid, vals in rows}, index=samps)
keep = pm[pm.probe.isin(df.columns)].set_index("probe").symbol
# mean of probes per gene (matrix already log2)
gene_mat = df.T.groupby(keep).mean().T
out = gene_mat.copy()
out.index.name = "gsm"
out.to_csv(os.path.join(ST, "v41_gse44001_9genes_expression.csv"))
clin = pd.read_csv(os.path.join(DATA, "GSE44001_candidate_expression_clinical.csv"))
m = clin[["gsm", "Stage", "diameter", "dfs_months", "dfs_event"]].merge(out.reset_index(), on="gsm", how="inner")
m.to_csv(os.path.join(ST, "v41_gse44001_9genes_clinical.csv"), index=False)
print("wrote", out.shape, "merged", m.shape, "events", int(m.dfs_event.sum()))