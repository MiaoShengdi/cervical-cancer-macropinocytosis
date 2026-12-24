# -*- coding: utf-8 -*-
"""Prepare GSE145372 cervical adenocarcinoma RNA-seq (4 ADC vs 4 normal)."""
import gzip
import os
import numpy as np
import pandas as pd

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮"
GEO = os.path.join(ROOT, "data", "GEO", "GSE145372")
OUT = os.path.join(ROOT, "data", "processed")
os.makedirs(OUT, exist_ok=True)

# ---- metadata from series matrix ----
meta = {}
with gzip.open(os.path.join(GEO, "GSE145372_series_matrix.txt.gz"), "rt", encoding="utf-8", errors="ignore") as h:
    for line in h:
        if line.startswith("!series_matrix_table_begin"):
            break
        p = line.rstrip("\n").split("\t")
        k = p[0]
        if k in ("!Sample_title", "!Sample_geo_accession", "!Sample_source_name_ch1",
                 "!Sample_characteristics_ch1", "!Sample_library_strategy"):
            meta.setdefault(k, []).append([x.strip('"') for x in p[1:]])

titles = meta["!Sample_title"][0]
gsms = meta["!Sample_geo_accession"][0]
sources = meta["!Sample_source_name_ch1"][0]
strategies = meta["!Sample_library_strategy"][0]
chs = meta["!Sample_characteristics_ch1"]
rows = []
for i, title in enumerate(titles):
    if "mirna" in title.lower() or strategies[i] != "RNA-Seq":
        continue
    vals = [row[i] for row in chs if i < len(row) and row[i]]
    blob = " | ".join(vals + [sources[i], title]).lower()
    if "adenocarcinoma" in blob:
        group = "ADC"
    elif "normal" in blob:
        group = "Normal"
    else:
        group = "Exclude"
    rows.append({
        "GSM": gsms[i], "title": title, "group": group,
        "site": "tumor" if group == "ADC" else ("normal" if group == "Normal" else "exclude"),
        "characteristics": " | ".join(vals),
    })
info = pd.DataFrame(rows)
print("GSE145372 RNA-seq groups:", info["group"].value_counts().to_dict())
print(info[["GSM", "title", "group"]].to_string(index=False))
title2gsm = dict(zip(info["title"], info["GSM"]))

# ---- counts ----
counts = pd.read_csv(os.path.join(GEO, "GSE145372_All.counts.RNA.txt.gz"), sep="\t")
counts = counts.loc[:, ~counts.columns.str.contains("^Unnamed")]
counts = counts.set_index("AccID")
counts.columns = [title2gsm.get(c, c) for c in counts.columns]
missing_cols = [c for c in info["GSM"] if c not in counts.columns]
if missing_cols:
    raise RuntimeError(f"Missing count columns: {missing_cols}")
counts = counts[info["GSM"]].apply(pd.to_numeric, errors="coerce").fillna(0)
counts.index = counts.index.astype(str).str.strip().str.upper()
counts = counts.groupby(counts.index).sum()
print("Counts matrix:", counts.shape)

# log2 CPM for compatibility / MP score
lib = counts.sum(axis=0)
cpm = counts.div(lib, axis=1) * 1e6
logcpm = np.log2(cpm + 1)
logcpm.to_csv(os.path.join(OUT, "GSE145372_symbol_expr.csv"), index_label="ID_REF")
counts.to_csv(os.path.join(OUT, "GSE145372_symbol_counts.csv"), index_label="ID_REF")
info.to_csv(os.path.join(OUT, "GSE145372_metadata.csv"), index=False)

genes = [x.strip().upper() for x in open(os.path.join(ROOT, "..", "巨胞饮相关基因列表.txt"), encoding="utf-8-sig") if x.strip()]
genes = list(dict.fromkeys(genes))
present = [g for g in genes if g in counts.index]
print(f"110 macropinocytosis genes present: {len(present)}/{len(genes)}")
if "ITGB1" in logcpm.index:
    x = logcpm.loc["ITGB1", info.loc[info.group == "ADC", "GSM"]].values
    y = logcpm.loc["ITGB1", info.loc[info.group == "Normal", "GSM"]].values
    print("ITGB1 log2CPM ADC:", np.round(x, 2), "Normal:", np.round(y, 2),
          "logFC:", round(float(x.mean() - y.mean()), 3))
print("Wrote processed GSE145372 files to", OUT)