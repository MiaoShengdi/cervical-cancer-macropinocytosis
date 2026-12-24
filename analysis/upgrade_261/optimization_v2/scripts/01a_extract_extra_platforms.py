# Extract extra platform/probe information to recover ITGB1/ACTR2 where possible.
# 1) GSE6473 GPL3054 probe 2678 (X07979) = ITGB1, missing from processed symbol matrix.
# 2) GSE39001 GPL6244 (HuGene 1.0 ST) subset: 18 SCC + 1 ACC + 5 normal, used only as cross-platform sensitivity.
import os, gzip, re
import numpy as np
import pandas as pd

root = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究"
proj = os.path.join(root, "多组学整合_巨胞饮")
proc = os.path.join(proj, "data", "processed")
out = os.path.join(proj, "upgrade_261", "optimization_v2", "01_bulk_gene_level_meta", "inputs")
os.makedirs(out, exist_ok=True)

# --- 1) GSE6473 add ITGB1 probe 2678 ---
raw = os.path.join(proj, "data", "GEO", "GSE6473", "GSE6473-GPL3054_series_matrix.txt.gz")
with gzip.open(raw, "rt", errors="ignore") as h:
    lines = h.readlines()
i = [k for k, l in enumerate(lines) if l.startswith("!series_matrix_table_begin")][0]
j = [k for k, l in enumerate(lines) if l.startswith("!series_matrix_table_end")][0]
hdr = [x.strip('"') for x in lines[i + 1].rstrip("\n").split("\t")]
rows = [l.rstrip("\n").split("\t") for l in lines[i + 2:j]]
mat = pd.DataFrame(rows, columns=hdr)
mat["ID_REF"] = mat["ID_REF"].astype(str).str.strip()
hit = mat[mat["ID_REF"] == "2678"]
assert len(hit) == 1, hit.shape
vals = hit.iloc[0, 1:].astype(float).values
expr = pd.read_csv(os.path.join(proc, "GSE6473_symbol_expr.csv"))
gene_col = expr.columns[0]
expr[gene_col] = expr[gene_col].astype(str).str.strip()
expr = expr[expr[gene_col] != "ITGB1"].copy()
itgb1_row = pd.DataFrame([[ "ITGB1" ] + list(vals)], columns=expr.columns)
expr2 = pd.concat([expr, itgb1_row], ignore_index=True)
expr2.to_csv(os.path.join(out, "GSE6473_plus_ITGB1_symbol_expr.csv"), index=False)
print("GSE6473 augmented genes:", expr2.shape, "ITGB1 added from probe 2678")

# --- 2) GSE39001 GPL6244 symbol matrix ---
raw6244 = os.path.join(proj, "data", "GEO", "GSE39001", "GSE39001-GPL6244_series_matrix.txt.gz")
with gzip.open(raw6244, "rt", errors="ignore") as h:
    lines = h.readlines()
i = [k for k, l in enumerate(lines) if l.startswith("!series_matrix_table_begin")][0]
j = [k for k, l in enumerate(lines) if l.startswith("!series_matrix_table_end")][0]
hdr = [x.strip('"') for x in lines[i + 1].rstrip("\n").split("\t")]
rows = [l.rstrip("\n").split("\t") for l in lines[i + 2:j]]
mat = pd.DataFrame(rows, columns=hdr)
mat["ID_REF"] = mat["ID_REF"].astype(str).str.strip()
mat = mat.set_index("ID_REF")
for c in mat.columns:
    mat[c] = pd.to_numeric(mat[c], errors="coerce")
mat = mat.dropna(how="all")
# sample titles
titles_line = [l for l in lines[:i] if l.startswith("!Sample_title")][0].rstrip("\n").split("\t")
titles = [x.strip('"') for x in titles_line[1:]]
gsms_line = [l for l in lines[:i] if l.startswith("!Sample_geo_accession")][0].rstrip("\n").split("\t")
gsms = [x.strip('"') for x in gsms_line[1:]]
assert gsms == list(mat.columns), (gsms[:3], list(mat.columns)[:3])
meta6244 = pd.DataFrame({"GSM": gsms, "title": titles})
# sample id in title
meta6244["sample_id"] = meta6244["title"].str.extract(r"(CEXO-\d+|R\d+ST)")[0]
# TableS1 histology
tab = pd.read_excel(os.path.join(proj, "data", "GEO", "GSE39001", "GSE39001_TableS1.xlsx"),
                    sheet_name="Hoja1", header=None)
t = tab.iloc[2:146, [1, 2, 3, 4, 5, 6]]
t.columns = ["sample_id", "Histology", "Stage", "HPV", "Age", "Technique"]
t = t.dropna(subset=["sample_id"])
hist = dict(zip(t["sample_id"].astype(str).str.strip(), t["Histology"].astype(str).str.strip()))
def map_group(row):
    sid = row["sample_id"]
    if sid.startswith("CEXO"):
        return "Normal", "NCE"
    key = sid.replace("ST", "")
    h = hist.get(key, "NA")
    if h == "ACC": return "ADC", h
    if h == "SCC": return "CSCC", h
    return "Other", h
meta6244[["group", "histology"]] = meta6244.apply(lambda r: pd.Series(map_group(r)), axis=1)
print("GPL6244 sample groups:", meta6244.groupby("group").size().to_dict(), meta6244["histology"].value_counts().to_dict())

# annotation GPL6244
ann = pd.read_csv(os.path.join(root, "261.OE资料", "261.OE资料", "03.download", "GSE36980", "GPL6244-17930.txt"),
                  sep="\t", comment="#", dtype=str)
print("annotation columns:", ann.columns.tolist(), ann.shape)
ann["ID"] = ann["ID"].astype(str).str.strip()
def first_symbol(s):
    if pd.isna(s): return None
    first = str(s).split(" /// ")[0]
    parts = first.split(" // ")
    if len(parts) >= 2:
        sym = parts[1].strip()
        if sym and sym != "---":
            return sym
    return None
ann["symbol"] = ann["gene_assignment"].map(first_symbol)
ann = ann.dropna(subset=["symbol"])[["ID", "symbol"]]
ann["symbol"] = ann["symbol"].str.upper().str.strip()
m = mat.reset_index().merge(ann, left_on="ID_REF", right_on="ID", how="inner")
sample_cols = [c for c in mat.columns]
# keep probe with highest mean expression per gene
m["row_mean"] = m[sample_cols].mean(axis=1)
m = m.sort_values("row_mean", ascending=False).drop_duplicates("symbol")
symbol_expr = m[["symbol"] + sample_cols].rename(columns={"symbol": "gene"})
symbol_expr.to_csv(os.path.join(out, "GSE39001_GPL6244_symbol_expr.csv"), index=False)
meta6244.to_csv(os.path.join(out, "GSE39001_GPL6244_metadata.csv"), index=False)
print("GPL6244 symbol matrix:", symbol_expr.shape, "ITGB1", "ITGB1" in set(symbol_expr["gene"]), "ACTR2", "ACTR2" in set(symbol_expr["gene"]))
# check targeted genes
for g in ["ITGB1", "ACTR2", "ARPC1B"]:
    sub = symbol_expr[symbol_expr.gene == g]
    print(g, "present", len(sub) > 0)