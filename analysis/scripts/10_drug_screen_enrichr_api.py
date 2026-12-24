# -*- coding: utf-8 -*-
"""Query Enrichr directly (requests, explicit timeouts) for drug screening."""
import json, os, time, csv
import requests

BASE = "https://maayanlab.cloud/Enrichr"
PROJECT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮"
OUT = os.path.join(PROJECT, "results", "drug_screen")
os.makedirs(OUT, exist_ok=True)

def read_genes(path):
    with open(path, encoding="utf-8-sig") as f:
        return [x.strip() for x in f if x.strip()]

def add_list(genes, desc):
    txt = "\n".join(genes)
    for attempt in range(4):
        try:
            r = requests.post(BASE + "/addList", files={"list": ("list.txt", txt)}, data={"description": desc}, timeout=45)
            r.raise_for_status()
            js = r.json()
            uid = js.get("userListId")
            if uid:
                return uid
        except Exception as e:
            print("addList error:", e, flush=True)
            time.sleep(3 * (attempt + 1))
    raise RuntimeError("addList failed for " + desc)

def enrich(uid, library):
    for attempt in range(4):
        try:
            r = requests.get(BASE + "/enrich", params={"userListId": uid, "backgroundType": library}, timeout=60)
            r.raise_for_status()
            js = r.json()
            return js.get(library, [])
        except Exception as e:
            print("enrich error:", library, e, flush=True)
            time.sleep(3 * (attempt + 1))
    return []

def rows_from_results(query, library, res):
    rows = []
    for x in res:
        # [rank, term, pval, adjp, odds, combined, genes, oldp, oldadj]
        if len(x) < 7:
            continue
        rows.append({
            "query": query, "library": library, "rank": x[0], "term": x[1],
            "p_value": x[2], "adj_p": x[3], "odds_ratio": x[4],
            "combined_score": x[5], "genes": ";".join(x[6]) if isinstance(x[6], list) else x[6],
            "old_p": x[7] if len(x) > 7 else "", "old_adj_p": x[8] if len(x) > 8 else ""
        })
    return rows

queries = [
    ("CSCC_pos_top150", "input_CSCC_ITGB1_pos_top150.txt", ["LINCS_L1000_Chem_Pert_down", "DSigDB"]),
    ("CSCC_neg_top150", "input_CSCC_ITGB1_neg_top150.txt", ["LINCS_L1000_Chem_Pert_up", "DSigDB"]),
    ("ADC_pos_top150", "input_ADC_ITGB1_pos_top150.txt", ["LINCS_L1000_Chem_Pert_down", "DSigDB"]),
    ("ADC_neg_top150", "input_ADC_ITGB1_neg_top150.txt", ["LINCS_L1000_Chem_Pert_up", "DSigDB"]),
    ("CSCC_virtual_perturbation_63", "input_CSCC_virtual_perturbation_63genes.txt", ["LINCS_L1000_Chem_Pert_up", "LINCS_L1000_Chem_Pert_down", "DSigDB"]),
]

all_rows = []
for qname, fname, libs in queries:
    fpath = os.path.join(OUT, fname)
    if not os.path.exists(fpath):
        print("missing input:", fpath, flush=True)
        continue
    genes = read_genes(fpath)
    print("Query", qname, "n=", len(genes), flush=True)
    uid = add_list(genes, qname)
    for lib in libs:
        res = enrich(uid, lib)
        rows = rows_from_results(qname, lib, res)
        all_rows.extend(rows)
        with open(os.path.join(OUT, qname + "_" + lib + ".json"), "w", encoding="utf-8") as f:
            json.dump(res, f, ensure_ascii=False)
        print("  ", lib, "terms:", len(rows), flush=True)
        time.sleep(1)
    time.sleep(2)

fields = ["query", "library", "rank", "term", "p_value", "adj_p", "odds_ratio", "combined_score", "genes", "old_p", "old_adj_p"]
with open(os.path.join(OUT, "drug_screen_summary_all.csv"), "w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    for r in sorted(all_rows, key=lambda x: (x["query"], x["library"], x["p_value"])):
        w.writerow(r)
print("TOTAL rows:", len(all_rows), flush=True)
for qname, _, libs in queries:
    for lib in libs:
        sub = [r for r in all_rows if r["query"] == qname and r["library"] == lib]
        sub = sorted(sub, key=lambda x: x["adj_p"])[:5]
        print("\nTOP", qname, lib, flush=True)
        for r in sub:
            print("  ", r["term"], "p=", r["p_value"], "adjP=", r["adj_p"], "score=", r["combined_score"], flush=True)
print("DONE", flush=True)