import gzip, csv, os

base = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮"
v4 = os.path.join(base, "upgrade_261", "optimization_v4")
outdir = os.path.join(v4, "04_external_validation")
tabledir = os.path.join(outdir, "tables")
os.makedirs(tabledir, exist_ok=True)
os.makedirs(os.path.join(outdir, "data"), exist_ok=True)

# 1) GPL570 probe -> symbol
annot = os.path.join(base, "data", "GEO", "annotations", "GPL570.annot.gz")
probe2sym = {}
with gzip.open(annot, "rt", errors="replace") as f:
    header = None
    for line in f:
        if line.startswith("!platform_table_begin"):
            header = f.readline().rstrip("\n").split("\t")
            idx_id = header.index("ID"); idx_sym = header.index("Gene symbol")
            continue
        if header is None:
            continue
        if line.startswith("!platform_table_end") or not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) <= max(idx_id, idx_sym):
            continue
        pid, sym = parts[idx_id], parts[idx_sym]
        if not sym:
            continue
        # use first symbol when multi-mapped
        s = sym.split("///")[0].strip()
        if s:
            probe2sym[pid] = s
print("probes mapped:", len(probe2sym))

# 2) series matrix metadata + expression
mat = os.path.join(base, "data", "GEO", "GSE63514", "GSE63514_series_matrix.txt.gz")
sample_title = None; chars = []; sample_ids = None
expr = None
with gzip.open(mat, "rt", errors="replace") as f:
    for line in f:
        if line.startswith("!Sample_title"):
            sample_title = next(csv.reader([line], delimiter="\t"))[1:]
        elif line.startswith("!Sample_geo_accession"):
            sample_ids = next(csv.reader([line], delimiter="\t"))[1:]
        elif line.startswith("!Sample_characteristics_ch1"):
            chars.append(next(csv.reader([line], delimiter="\t"))[1:])
        elif line.startswith("!series_matrix_table_begin"):
            header = next(csv.reader([f.readline()], delimiter="\t"))
            col_ids = header[1:]
            # accumulate best probe per symbol by mean
            best = {}
            for row in csv.reader(f, delimiter="\t"):
                if not row or row[0].startswith("!series_matrix_table_end"):
                    break
                pid = row[0]
                sym = probe2sym.get(pid)
                if not sym:
                    continue
                vals = []
                ok = True
                for x in row[1:1+len(col_ids)]:
                    try:
                        v = float(x)
                        if v != v:  # NaN
                            ok = False; break
                        vals.append(v)
                    except Exception:
                        ok = False; break
                if not ok or len(vals) != len(col_ids):
                    continue
                m = sum(vals) / len(vals)
                if sym not in best or m > best[sym][0]:
                    best[sym] = (m, vals)
            genes = sorted(best.keys())
            expr = [best[g][1] for g in genes]
            break

print("samples:", len(sample_title), "genes:", len(expr))
# sample metadata
meta = {"sample_id": sample_ids, "title": sample_title}
# parse characteristics key:value
for i, chline in enumerate(chars):
    for j, val in enumerate(chline):
        if ":" in val:
            k, v = val.split(":", 1)
            meta.setdefault(k.strip().replace(" ", "_"), [""] * len(sample_title))[j] = v.strip()
# group from title prefix
groups = []
for t in sample_title:
    g = t.split("-")[0].lower()
    if "normal" in g: groups.append("Normal")
    elif "cin1" in g: groups.append("CIN1")
    elif "cin2" in g: groups.append("CIN2")
    elif "cin3" in g: groups.append("CIN3")
    elif "cancer" in g or "tumor" in g: groups.append("Cancer")
    else: groups.append(t)
meta["group"] = groups
# write metadata
cols = list(meta.keys())
with open(os.path.join(tabledir, "GSE63514_sample_metadata.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(cols)
    for j in range(len(sample_title)):
        w.writerow([meta[c][j] for c in cols])
from collections import Counter
print("group counts:", Counter(groups))
# write expression (genes x samples)
with gzip.open(os.path.join(outdir, "data", "GSE63514_gene_expr.csv.gz"), "wt", newline="") as f:
    w = csv.writer(f); w.writerow(["gene"] + col_ids)
    for g, vals in zip(genes, expr):
        w.writerow([g] + [f"{v:.6f}" for v in vals])
print("wrote", os.path.join(outdir, "data", "GSE63514_gene_expr.csv.gz"))