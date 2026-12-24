# -*- coding: utf-8 -*-
"""Build ranked drug candidate tables from Enrichr summaries."""
import pandas as pd, numpy as np, os

OUT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\results\drug_screen"
d = pd.read_csv(os.path.join(OUT, "drug_screen_by_drug.csv"))
q, lib = d["query"], d["library"]

c1 = d[(q == "CSCC_pos_top150") & (lib == "LINCS_L1000_Chem_Pert_down")].set_index("drug")
c2 = d[(q == "CSCC_neg_top150") & (lib == "LINCS_L1000_Chem_Pert_up")].set_index("drug")
a1 = d[(q == "ADC_pos_top150") & (lib == "LINCS_L1000_Chem_Pert_down")].set_index("drug")
a2 = d[(q == "ADC_neg_top150") & (lib == "LINCS_L1000_Chem_Pert_up")].set_index("drug")

idx = c1.index.intersection(c2.index)
s = pd.DataFrame(index=idx)
s["cscc_pos_down_adjp"] = c1.loc[idx, "best_adj_p"]
s["cscc_pos_down_nsig"] = c1.loc[idx, "n_signatures_adjp05"]
s["cscc_neg_up_adjp"] = c2.loc[idx, "best_adj_p"]
s["cscc_neg_up_nsig"] = c2.loc[idx, "n_signatures_adjp05"]
s["adc_pos_down_adjp"] = a1.reindex(idx)["best_adj_p"]
s["adc_pos_down_nsig"] = a1.reindex(idx)["n_signatures_adjp05"].fillna(0).astype(int)
s["adc_neg_up_adjp"] = a2.reindex(idx)["best_adj_p"]
s["adc_neg_up_nsig"] = a2.reindex(idx)["n_signatures_adjp05"].fillna(0).astype(int)
s["both_cscc"] = (s["cscc_pos_down_adjp"] < 0.05) & (s["cscc_neg_up_adjp"] < 0.05)
s["both_adc"] = (s["adc_pos_down_adjp"] < 0.05) & (s["adc_neg_up_adjp"] < 0.05)
s["min_nsig"] = s[["cscc_pos_down_nsig", "cscc_neg_up_nsig"]].min(axis=1)
s["reversal_score"] = (-np.log10(s["cscc_pos_down_adjp"]) - np.log10(s["cscc_neg_up_adjp"])
                       + 0.05 * (s["cscc_pos_down_nsig"] + s["cscc_neg_up_nsig"]))
s["hsp90_inhibitor"] = s.index.isin(["geldanamycin", "radicicol", "NVP-AUY922"])
s = s[s["both_cscc"]].sort_values("reversal_score", ascending=False)
s.to_csv(os.path.join(OUT, "drug_candidates_reversal_ranked.csv"), encoding="utf-8-sig")
s.head(30).to_csv(os.path.join(OUT, "drug_candidates_top30.csv"), encoding="utf-8-sig")
print("both_cscc:", s.shape[0], "both_adc:", int(s["both_adc"].sum()), "shared both:", int((s["both_cscc"] & s["both_adc"]).sum()))
print(s.head(20)[["cscc_pos_down_adjp", "cscc_pos_down_nsig", "cscc_neg_up_adjp", "cscc_neg_up_nsig",
                  "adc_pos_down_adjp", "adc_neg_up_adjp", "both_adc", "reversal_score"]].to_string())

# DSigDB top terms per query (for supportive table)
rows = []
for query in sorted(d["query"].unique()):
    x = d[(d["query"] == query) & (d["library"] == "DSigDB")].sort_values("best_adj_p").head(15)
    for _, r in x.iterrows():
        rows.append({"query": query, "term": r["drug"], "best_p": r["best_p"],
                     "best_adj_p": r["best_adj_p"], "best_combined": r["best_combined"],
                     "genes": r["best_genes"]})
pd.DataFrame(rows).to_csv(os.path.join(OUT, "DSigDB_top_candidates.csv"), index=False, encoding="utf-8-sig")

# also write top table with mechanism labels
mech = {
    "geldanamycin": "HSP90 inhibitor",
    "radicicol": "HSP90 inhibitor",
    "NVP-AUY922": "HSP90 inhibitor",
    "vorinostat": "HDAC inhibitor",
    "entinostat": "HDAC inhibitor",
    "mocetinostat": "HDAC inhibitor",
    "dasatinib": "SRC/ABL inhibitor",
    "pelitinib": "EGFR inhibitor",
    "withaferin-a": "withanolide (NF-kB/HSP90-client stress)",
    "celastrol": "triterpenoid (NF-kB/HSP90-client stress)",
    "mitoxantrone": "topoisomerase II inhibitor",
    "QL-XII-47": "investigational kinase inhibitor",
    "dabrafenib": "BRAF inhibitor",
    "afatinib": "EGFR/HER2 inhibitor",
}
t = s.head(30).copy()
t.insert(1, "mechanism_note", [mech.get(x, "") for x in t.index])
t.to_csv(os.path.join(OUT, "drug_candidates_top30_annotated.csv"), encoding="utf-8-sig")
print("DONE")