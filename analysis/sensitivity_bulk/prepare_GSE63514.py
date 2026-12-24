# -*- coding: utf-8 -*-
"""Sensitivity-only preparation of GSE63514 (CSCC 28 vs normal 24, GPL570)."""
import gzip, os
import numpy as np
import pandas as pd

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮"
GEO = os.path.join(ROOT, "data", "GEO")
OUT = os.path.join(ROOT, "sensitivity_bulk")
os.makedirs(OUT, exist_ok=True)
GENES = [x.strip().upper() for x in open(os.path.join(ROOT, "..", "巨胞饮相关基因列表.txt"), encoding="utf-8-sig") if x.strip()]
GENES = list(dict.fromkeys(GENES))

def read_series_matrix(path):
    meta = {}
    matrix_lines = []
    in_matrix = False
    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                in_matrix = True; continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_matrix:
                matrix_lines.append(line); continue
            parts = line.split("\t")
            key = parts[0]; vals = [x.strip('"') for x in parts[1:]]
            if key in ("!Sample_geo_accession", "!Sample_title", "!Sample_source_name_ch1"):
                meta[key] = vals
            elif key == "!Sample_characteristics_ch1":
                meta.setdefault(key, []).append(vals)
    header = [x.strip('"') for x in matrix_lines[0].split("\t")]
    rows = [[p[0].strip('"')] + [float(x) if x not in ("", "null", "NA") else np.nan for x in p[1:]] for p in (l.split("\t") for l in matrix_lines[1:])]
    expr = pd.DataFrame(rows, columns=header).set_index("ID_REF")
    return expr, meta

def read_annotation(path):
    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()
    start = next(i for i, x in enumerate(lines) if x.startswith("!platform_table_begin")) + 1
    header = lines[start].rstrip("\n").split("\t")
    data = [x.rstrip("\n").split("\t") for x in lines[start + 1:] if not x.startswith("!platform_table_end")]
    ann = pd.DataFrame(data, columns=header)
    print("annotation columns sample:", [c for c in ann.columns if "symbol" in c.lower() or c == "ID"])
    ann = ann[["ID", "Gene symbol"]].copy()
    ann["Gene symbol"] = ann["Gene symbol"].replace("", np.nan)
    ann = ann.dropna(subset=["Gene symbol"])
    ann["Gene symbol"] = ann["Gene symbol"].str.split("///").str[0].str.strip().str.upper()
    return dict(zip(ann["ID"], ann["Gene symbol"]))

def collapse_to_symbol(expr, probe2gene):
    if np.nanmax(expr.values) > 100:
        expr = np.log2(expr.clip(lower=0) + 1)
    symbols = expr.index.map(probe2gene)
    keep = pd.Series(symbols, index=expr.index).notna()
    expr = expr.loc[keep].copy()
    expr.index = symbols[keep]
    means = expr.mean(axis=1)
    order = pd.DataFrame({"gene": expr.index, "mean": means.values}).sort_values("mean", ascending=False)
    expr = expr.loc[~expr.index.duplicated(keep="first")]
    return expr

expr, meta = read_series_matrix(os.path.join(GEO, "GSE63514", "GSE63514_series_matrix.txt.gz"))
print("GSE63514 raw shape", expr.shape, "range", float(np.nanmin(expr.values)), float(np.nanmax(expr.values)))
ch = meta["!Sample_characteristics_ch1"]
samps = []
for i, gsm in enumerate(meta["!Sample_geo_accession"]):
    d = {}
    for row in ch:
        if ":" in row[i]:
            k, v = row[i].split(":", 1); d[k.strip()] = v.strip()
    tissue = d.get("tissue type", "").lower()
    if "squamous epithelial cancer" in tissue:
        group = "CSCC"
    elif "normal cervical epithelium" in tissue:
        group = "Normal"
    else:
        group = "Exclude"
    samps.append({"GSM": gsm, "title": meta["!Sample_title"][i], "group": group, "tissue_type": d.get("tissue type", ""), "dissection": d.get("dissection", "")})
info = pd.DataFrame(samps)
print("GSE63514 groups:", info["group"].value_counts().to_dict())
print("GSE63514 dissection by group:")
print(pd.crosstab(info["group"], info["dissection"]))

ann = read_annotation(os.path.join(GEO, "annotations", "GPL570.annot.gz"))
expr_sym = collapse_to_symbol(expr, ann)
print("GSE63514 symbol expr", expr_sym.shape)
found = [g for g in GENES if g in expr_sym.index]
print("MP genes found", len(found), "ITGB1", "ITGB1" in expr_sym.index, "missing", [g for g in GENES if g not in expr_sym.index])
expr_sym.to_csv(os.path.join(OUT, "GSE63514_symbol_expr.csv"))
info.to_csv(os.path.join(OUT, "GSE63514_metadata.csv"), index=False)