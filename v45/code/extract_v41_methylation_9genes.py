# -*- coding: utf-8 -*-
"""Stream HM450 beta matrix and compute promoter-mean beta for the nine screen-positive genes."""
import os, gzip, csv
import numpy as np
import pandas as pd

BASE = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261"
INP = os.path.join(BASE, "optimization_v4", "inputs")
ST = os.path.join(BASE, "08_manuscript", "v41_high_density", "source_tables")
ann = pd.read_csv(os.path.join(ST, "v41_methylation_probes_9genes.csv"))
probes = set(ann.probe)
print("target probes:", len(probes))
rows = []
with gzip.open(os.path.join(INP, "HumanMethylation450.gz"), "rt") as fin:
    header = fin.readline().rstrip("\n").split("\t")
    samps = header[1:]
    for line in fin:
        pid = line.split("\t", 1)[0]
        if pid in probes:
            vals = line.rstrip("\n").split("\t")[1:]
            rows.append([pid] + vals)
print("kept probe rows:", len(rows))
beta = pd.DataFrame(rows, columns=["probe"] + samps).set_index("probe")
# primary tumours only (-01 suffix at the end)
tum_cols = [c for c in beta.columns if c.strip().endswith("-01")]
print("primary tumour columns:", len(tum_cols))
beta = beta[tum_cols].apply(pd.to_numeric, errors="coerce")
beta.columns = [c.strip()[:12] for c in tum_cols]
# if duplicated sample12, average
beta = beta.T.groupby(level=0).mean().T
out = pd.DataFrame(index=beta.columns)
out.index.name = "sample12"
for g, sub in ann[ann.is_promoter == True].groupby("gene"):
    pp = [p for p in sub.probe if p in beta.index]
    out[g] = beta.loc[pp].mean(axis=0, skipna=True).values
    print(g, "promoter probes present:", len(pp), "of", len(sub))
out.to_csv(os.path.join(ST, "v41_tcga_methylation_promoter_9genes.csv.gz"), compression="gzip")
print("wrote", out.shape)