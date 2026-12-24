# -*- coding: utf-8 -*-
"""Summarize Enrichr JSON results (correct Enrichr column mapping)."""
import os, json, csv, re
from collections import defaultdict

OUT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\results\drug_screen"

def parse_term(t):
    # LINCS term: LJP... CELL TIME-DRUG-DOSE ; keep drug name (may contain hyphens)
    if t.startswith(("LJP", "CPC", "L1000", "LINCS")):
        m = re.search(r"\d+[HM]-(.+)-([0-9.]+)$", t)
        if m:
            return m.group(1)
    return t

raw_rows = []
for fn in sorted(os.listdir(OUT)):
    if not fn.endswith(".json"):
        continue
    base = fn[:-5]
    # query_library split at last occurrence of known library token
    for lib in ["LINCS_L1000_Chem_Pert_down", "LINCS_L1000_Chem_Pert_up", "DSigDB"]:
        if base.endswith("_" + lib):
            query = base[:-(len(lib) + 1)]
            library = lib
            break
    else:
        continue
    data = json.load(open(os.path.join(OUT, fn), encoding="utf-8"))
    for x in data:
        if not isinstance(x, list) or len(x) < 7:
            continue
        raw_rows.append({
            "query": query, "library": library,
            "rank": x[0], "term": x[1], "p_value": float(x[2]),
            "odds_ratio": float(x[3]), "combined_score": float(x[4]),
            "genes": ";".join(x[5]) if isinstance(x[5], list) else str(x[5]),
            "adj_p": float(x[6]),
            "old_p": x[7] if len(x) > 7 else "",
            "old_adj_p": x[8] if len(x) > 8 else "",
            "drug": parse_term(x[1]),
        })

fields = ["query", "library", "rank", "term", "drug", "p_value", "adj_p", "odds_ratio", "combined_score", "genes", "old_p", "old_adj_p"]
with open(os.path.join(OUT, "drug_screen_summary_all.csv"), "w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    for r in sorted(raw_rows, key=lambda x: (x["query"], x["library"], x["p_value"])):
        w.writerow({k: r.get(k, "") for k in fields})

# aggregate by drug per query/library
agg = defaultdict(list)
for r in raw_rows:
    agg[(r["query"], r["library"], r["drug"])].append(r)
agg_rows = []
for (q, lib, drug), rows in agg.items():
    rows_sorted = sorted(rows, key=lambda z: z["adj_p"])
    best = rows_sorted[0]
    n_sig = sum(1 for z in rows if z["adj_p"] < 0.05)
    n_nom = sum(1 for z in rows if z["p_value"] < 0.05)
    agg_rows.append({
        "query": q, "library": lib, "drug": drug, "n_signatures": len(rows),
        "n_signatures_adjp05": n_sig, "n_signatures_p05": n_nom,
        "best_p": best["p_value"], "best_adj_p": best["adj_p"],
        "best_combined": best["combined_score"], "best_term": best["term"],
        "best_genes": best["genes"],
    })
agg_fields = list(agg_rows[0].keys()) if agg_rows else []
with open(os.path.join(OUT, "drug_screen_by_drug.csv"), "w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=agg_fields)
    w.writeheader()
    for r in sorted(agg_rows, key=lambda x: (x["query"], x["library"], x["best_p"], -x["n_signatures_p05"])):
        w.writerow(r)

print("raw rows:", len(raw_rows), "aggregated drug rows:", len(agg_rows), flush=True)
for q in sorted(set(r["query"] for r in raw_rows)):
    for lib in sorted(set(r["library"] for r in raw_rows if r["query"] == q)):
        sub = [r for r in agg_rows if r["query"] == q and r["library"] == lib]
        sub = sorted(sub, key=lambda x: (x["best_adj_p"], -x["n_signatures_p05"]))[:12]
        print("\nTOP", q, lib, "n_drugs_sig_adjp05=",
              sum(1 for r in agg_rows if r["query"] == q and r["library"] == lib and r["n_signatures_adjp05"] > 0), flush=True)
        for r in sub:
            print("  ", r["drug"], "bestP=%.2g" % r["best_p"], "bestAdjP=%.2g" % r["best_adj_p"],
                  "n_adjP<0.05=%d" % r["n_signatures_adjp05"], "genes=", r["best_genes"][:80], flush=True)

# reversal intersection CSCC
def drug_set(q, lib, cutoff=0.05):
    return set(r["drug"] for r in agg_rows if r["query"] == q and r["library"] == lib and r["best_adj_p"] < cutoff)
for cutoff in [0.05, 0.1, 0.2]:
    a = drug_set("CSCC_pos_top150", "LINCS_L1000_Chem_Pert_down", cutoff)
    b = drug_set("CSCC_neg_top150", "LINCS_L1000_Chem_Pert_up", cutoff)
    c = drug_set("ADC_pos_top150", "LINCS_L1000_Chem_Pert_down", cutoff)
    d = drug_set("ADC_neg_top150", "LINCS_L1000_Chem_Pert_up", cutoff)
    print("cutoff", cutoff, "CSCC reversal both:", len(a & b), "ADC reversal both:", len(c & d), "shared CSCC&ADC:", len((a & b) & (c & d)), flush=True)
    if a & b:
        print("  CSCC shared:", sorted(a & b)[:30], flush=True)
print("DONE", flush=True)