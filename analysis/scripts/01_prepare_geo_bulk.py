# -*- coding: utf-8 -*-
"""Prepare GEO cervical cancer bulk expression matrices and sample metadata."""
import gzip
import json
import os
import re
import time
import pandas as pd
import numpy as np
import requests

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮"
GEO = os.path.join(ROOT, "data", "GEO")
OUT = os.path.join(ROOT, "data", "processed")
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
                in_matrix = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_matrix:
                matrix_lines.append(line)
                continue
            parts = line.split("\t")
            key = parts[0]
            vals = [x.strip('"') for x in parts[1:]]
            if key in ("!Sample_geo_accession", "!Sample_title", "!Sample_source_name_ch1"):
                meta[key] = vals
            elif key == "!Sample_characteristics_ch1":
                meta.setdefault(key, []).append(vals)
    header = [x.strip('"') for x in matrix_lines[0].split("\t")]
    rows = []
    for line in matrix_lines[1:]:
        p = line.split("\t")
        rows.append([p[0].strip('"')] + [float(x) if x not in ("", "null", "NA") else np.nan for x in p[1:]])
    expr = pd.DataFrame(rows, columns=header).set_index("ID_REF")
    return expr, meta


def read_annotation(path):
    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()
    start = next(i for i, x in enumerate(lines) if x.startswith("!platform_table_begin")) + 1
    header = lines[start].rstrip("\n").split("\t")
    data = [x.rstrip("\n").split("\t") for x in lines[start + 1:] if not x.startswith("!platform_table_end")]
    ann = pd.DataFrame(data, columns=header)
    ann = ann[["ID", "Gene symbol"]].copy()
    ann["Gene symbol"] = ann["Gene symbol"].replace("", np.nan)
    ann = ann.dropna(subset=["Gene symbol"])
    ann["Gene symbol"] = ann["Gene symbol"].str.split("///").str[0].str.strip().str.upper()
    return dict(zip(ann["ID"], ann["Gene symbol"]))


def collapse_to_symbol(expr, probe2gene, log_if_needed=True):
    if log_if_needed and np.nanmax(expr.values) > 100:
        expr = np.log2(expr.clip(lower=0) + 1)
    symbols = expr.index.map(probe2gene)
    keep = pd.Series(symbols, index=expr.index).notna()
    expr = expr.loc[keep].copy()
    expr.index = symbols[keep]
    # representative probe = highest mean expression
    means = expr.mean(axis=1)
    order = pd.DataFrame({"gene": expr.index, "mean": means.values}).sort_values("mean", ascending=False)
    expr = expr.loc[~expr.index.duplicated(keep="first")]
    return expr


# GSE39001 GPL201 (both CSCC and ADC; histology from PLOS One Table S1)
expr, meta = read_series_matrix(os.path.join(GEO, "GSE39001", "GSE39001-GPL201_series_matrix.txt.gz"))
ch = meta["!Sample_characteristics_ch1"]
ch_dict = [{kv.split(":", 1)[0].strip(): kv.split(":", 1)[1].strip() for kv in row if ":" in kv} for row in ch]
# merge dict per sample
samps = []
for i, gsm in enumerate(meta["!Sample_geo_accession"]):
    d = {}
    for row in ch:
        if ":" in row[i]:
            k, v = row[i].split(":", 1)
            d[k.strip()] = v.strip()
    samps.append(d)
info = pd.DataFrame(samps)
info["GSM"] = meta["!Sample_geo_accession"]
info["title"] = meta["!Sample_title"]
info["source"] = meta["!Sample_source_name_ch1"]
info["sample_id"] = info["sample id"]
print("GSE39001 GPL201 tissue counts:", info["tissue"].value_counts().to_dict())

tab = pd.read_excel(os.path.join(GEO, "GSE39001", "GSE39001_TableS1.xlsx"), header=2)
tab.columns = [str(c).strip() for c in tab.columns]
tab = tab.dropna(subset=["Samplea"])
hmap = dict(zip(tab["Samplea"].astype(str).str.strip(), tab["Histology"].astype(str).str.strip()))
info["histology"] = info["sample_id"].map(hmap)
info.loc[info["clinic"].eq("Control"), "histology"] = "Normal"
info["group"] = info["histology"].map({"SCC": "CSCC", "ACC": "ADC", "ASCC": "ASCC", "Normal": "Normal"})
info["site"] = info["tissue"].map(lambda x: "endocervix" if "endocervix" in str(x).lower() else ("exocervix" if "exocervix" in str(x).lower() else "tumor"))
print("GSE39001 mapped groups:", info["group"].value_counts(dropna=False).to_dict())
print("GSE39001 unmatched:", info.loc[info["group"].isna(), ["sample_id", "title", "histology"]].to_string(index=False))

ann = read_annotation(os.path.join(GEO, "annotations", "GPL201.annot.gz"))
e390 = collapse_to_symbol(expr, ann, log_if_needed=False)
e390.to_csv(os.path.join(OUT, "GSE39001_GPL201_symbol_expr.csv"))
info.to_csv(os.path.join(OUT, "GSE39001_GPL201_metadata.csv"), index=False)

# GSE9750 (CSCC vs Normal; one ADC excluded)
expr, meta = read_series_matrix(os.path.join(GEO, "GSE9750", "GSE9750_series_matrix.txt.gz"))
titles = meta["!Sample_title"]
ch = meta["!Sample_characteristics_ch1"]
samps = []
for i, gsm in enumerate(meta["!Sample_geo_accession"]):
    vals = [row[i] for row in ch]
    strv = " | ".join(vals).lower()
    if "cell line" in titles[i].lower():
        group = "Cell_line"
    elif "normal cervix" in titles[i].lower():
        group = "Normal"
    elif "adenocarcinoma" in strv:
        group = "ADC"
    else:
        group = "CSCC"
    samps.append({"GSM": gsm, "title": titles[i], "group": group, "site": "tumor" if group in ("CSCC", "ADC") else ("normal" if group == "Normal" else "cell_line"), "characteristics": " | ".join(vals)})
info = pd.DataFrame(samps)
print("GSE9750 groups:", info["group"].value_counts().to_dict())
ann = read_annotation(os.path.join(GEO, "annotations", "GPL96.annot.gz"))
e9750 = collapse_to_symbol(expr, ann, log_if_needed=True)
e9750.to_csv(os.path.join(OUT, "GSE9750_symbol_expr.csv"))
info.to_csv(os.path.join(OUT, "GSE9750_metadata.csv"), index=False)

# GSE7803 (CSCC vs Normal; exclude HSIL and test samples)
expr, meta = read_series_matrix(os.path.join(GEO, "GSE7803", "GSE7803_series_matrix.txt.gz"))
titles = meta["!Sample_title"]
ch = meta["!Sample_characteristics_ch1"]
samps = []
for i, gsm in enumerate(meta["!Sample_geo_accession"]):
    vals = [row[i] for row in ch]
    strv = " | ".join(vals).lower()
    if "frank carcinoma" in strv:
        group = "CSCC"
    elif strv.strip() == "normal" or "normal" in strv and "intraepithelial" not in strv:
        group = "Normal"
    else:
        group = "Exclude"
    samps.append({"GSM": gsm, "title": titles[i], "group": group, "site": "tumor" if group == "CSCC" else ("normal" if group == "Normal" else "exclude"), "characteristics": " | ".join(vals)})
info = pd.DataFrame(samps)
print("GSE7803 groups:", info["group"].value_counts().to_dict())
e7803 = collapse_to_symbol(expr, ann, log_if_needed=True)
e7803.to_csv(os.path.join(OUT, "GSE7803_symbol_expr.csv"))
info.to_csv(os.path.join(OUT, "GSE7803_metadata.csv"), index=False)

# GSE6473 GPL3054 (independent CSCC and ADC cohort; 4 normal cervix, exclude uvula)
expr, meta = read_series_matrix(os.path.join(GEO, "GSE6473", "GSE6473-GPL3054_series_matrix.txt.gz"))
titles = meta["!Sample_title"]
ch = meta["!Sample_characteristics_ch1"]
samps = []
for i, gsm in enumerate(meta["!Sample_geo_accession"]):
    vals = [row[i] for row in ch]
    strv = (" ".join(vals) + " " + titles[i]).lower()
    if "uvula" in strv:
        group = "Exclude"
    elif "adenocarcinoma" in strv or "adenoarcinoma" in strv:
        group = "ADC"
    elif "squamous cell carcinoma" in strv:
        group = "CSCC"
    elif "normal" in strv and ("cervi" in strv):
        group = "Normal"
    else:
        group = "Exclude"
    samps.append({"GSM": gsm, "title": titles[i], "group": group, "site": "tumor" if group in ("CSCC", "ADC") else ("normal" if group == "Normal" else "exclude"), "characteristics": " | ".join(vals)})
info = pd.DataFrame(samps)
print("GSE6473 groups:", info["group"].value_counts().to_dict())

cache = os.path.join(GEO, "annotations", "GPL3054_accession_symbol.json")
if os.path.exists(cache):
    acc2sym = json.load(open(cache, encoding="utf-8"))
else:
    probe2acc = {}
    with gzip.open(os.path.join(GEO, "annotations", "GPL3054_family.soft.gz"), "rt", encoding="utf-8", errors="ignore") as f:
        in_tab = False
        header = None
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tab = True
                header = next(f).rstrip("\n").split("\t")
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_tab:
                p = line.rstrip("\n").split("\t")
                if len(p) >= len(header):
                    d = dict(zip(header, p))
                    acc = d.get("GB_ACC", "").strip()
                    if d.get("ID", "") and acc:
                        probe2acc[d["ID"].strip()] = acc
    accs = sorted(set(probe2acc.values()))
    acc2sym = {}
    for start in range(0, len(accs), 400):
        batch = accs[start:start + 400]
        try:
            r = requests.post("https://mygene.info/v3/query", json={"q": batch, "scopes": "accession", "species": "human", "fields": "symbol"}, timeout=60)
            r.raise_for_status()
            for hit in r.json():
                sym = hit.get("symbol")
                if sym:
                    acc2sym[hit.get("query")] = str(sym).upper()
        except Exception as e:
            print("mygene batch failed", start, e)
        time.sleep(0.2)
    json.dump(acc2sym, open(cache, "w", encoding="utf-8"))
probe2sym = {pid: acc2sym.get(acc) for pid, acc in probe2acc.items()} if 'probe2acc' in globals() else None
# If cache loaded, rebuild probe->symbol by re-reading annotation IDs
if probe2sym is None or len(probe2sym) == 0:
    probe2acc = {}
    with gzip.open(os.path.join(GEO, "annotations", "GPL3054_family.soft.gz"), "rt", encoding="utf-8", errors="ignore") as f:
        in_tab = False
        header = None
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tab = True
                header = next(f).rstrip("\n").split("\t")
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_tab:
                p = line.rstrip("\n").split("\t")
                if len(p) >= len(header):
                    d = dict(zip(header, p))
                    acc = d.get("GB_ACC", "").strip()
                    if d.get("ID", "") and acc:
                        probe2acc[d["ID"].strip()] = acc
    probe2sym = {pid: acc2sym.get(acc) for pid, acc in probe2acc.items()}
probe2sym = {k: v for k, v in probe2sym.items() if v}
expr.index = expr.index.astype(str)
e6473 = collapse_to_symbol(expr, probe2sym, log_if_needed=False)
e6473.to_csv(os.path.join(OUT, "GSE6473_symbol_expr.csv"))
info.to_csv(os.path.join(OUT, "GSE6473_metadata.csv"), index=False)
print("GSE6473 probes mapped:", len(probe2sym), "expr genes:", e6473.shape[0])

# Check coverage of 110 MP genes
for name, d in [("GSE39001", e390), ("GSE9750", e9750), ("GSE7803", e7803), ("GSE6473", e6473)]:
    found = [g for g in GENES if g in d.index]
    missing = [g for g in GENES if g not in d.index]
    print(name, "MP genes found", len(found), "missing", missing)