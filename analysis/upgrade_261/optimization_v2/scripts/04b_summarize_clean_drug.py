# Summarize clean ADC meta DrugReflector results and compare with old (leaky) ADC meta & external GSE145372
import os, glob
import pandas as pd
import numpy as np
from scipy.stats import spearmanr

root = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
old_dir = os.path.join(root, "05_drugreflector", "results")
new_dir = os.path.join(root, "optimization_v2", "04_drugreflector_clean", "results")
tab_dir = os.path.join(root, "optimization_v2", "04_drugreflector_clean", "tables")
os.makedirs(tab_dir, exist_ok=True)

def load(path):
    d = pd.read_csv(path, skiprows=[1], index_col=0)
    d.index = d.index.astype(str)
    d = d.sort_values("logit", ascending=False)
    d["rank_calc"] = np.arange(1, len(d) + 1)
    return d

sig_paths = {
    "CSCC_meta_Tumor_vs_Normal": os.path.join(old_dir, "CSCC_meta_Tumor_vs_Normal_results.csv"),
    "ADC_meta_old_with_GSE145372_Tumor_vs_Normal": os.path.join(old_dir, "ADC_meta_Tumor_vs_Normal_results.csv"),
    "ADC_meta_v2_clean_Tumor_vs_Normal": os.path.join(new_dir, "ADC_meta_v2_clean_Tumor_vs_Normal_results.csv"),
    "GSE145372_external_Tumor_vs_Normal": os.path.join(new_dir, "GSE145372_external_Tumor_vs_Normal_results.csv"),
    "CSCC_meta_Normal_vs_Tumor": os.path.join(old_dir, "CSCC_meta_Normal_vs_Tumor_results.csv"),
    "ADC_meta_old_with_GSE145372_Normal_vs_Tumor": os.path.join(old_dir, "ADC_meta_Normal_vs_Tumor_results.csv"),
    "ADC_meta_v2_clean_Normal_vs_Tumor": os.path.join(new_dir, "ADC_meta_v2_clean_Normal_vs_Tumor_results.csv"),
    "GSE145372_external_Normal_vs_Tumor": os.path.join(new_dir, "GSE145372_external_Normal_vs_Tumor_results.csv"),
}
res = {}
rows = []
for name, fp in sig_paths.items():
    if not os.path.exists(fp):
        print("missing", name, fp); continue
    d = load(fp)
    res[name] = d
    top10 = d.head(10).index.tolist()
    rows.append({"signature": name, "n_compounds": len(d), "top1": d.index[0], "top1_logit": d["logit"].iloc[0],
                 "top1_prob": d["prob"].iloc[0], "top2": d.index[1], "top3": d.index[2],
                 "top10": ";".join(top10)})
    d.head(30).to_csv(os.path.join(tab_dir, f"clean_drug_top30_{name}.csv"))
    d.to_csv(os.path.join(tab_dir, f"clean_drug_top500_{name}.csv"))
pd.DataFrame(rows).to_csv(os.path.join(tab_dir, "clean_drug_runs_summary.csv"), index=False)

pairs = []
disease_pairs = [
    ("CSCC_meta_Tumor_vs_Normal", "ADC_meta_old_with_GSE145372_Tumor_vs_Normal"),
    ("CSCC_meta_Tumor_vs_Normal", "ADC_meta_v2_clean_Tumor_vs_Normal"),
    ("ADC_meta_old_with_GSE145372_Tumor_vs_Normal", "GSE145372_external_Tumor_vs_Normal"),
    ("ADC_meta_v2_clean_Tumor_vs_Normal", "GSE145372_external_Tumor_vs_Normal"),
    ("ADC_meta_old_with_GSE145372_Tumor_vs_Normal", "ADC_meta_v2_clean_Tumor_vs_Normal"),
    ("CSCC_meta_Normal_vs_Tumor", "ADC_meta_old_with_GSE145372_Normal_vs_Tumor"),
    ("CSCC_meta_Normal_vs_Tumor", "ADC_meta_v2_clean_Normal_vs_Tumor"),
    ("ADC_meta_v2_clean_Normal_vs_Tumor", "GSE145372_external_Normal_vs_Tumor"),
]
for a, b in disease_pairs:
    if a not in res or b not in res: continue
    da, db = res[a], res[b]
    rec = {"signature_A": a, "signature_B": b}
    for k in [10, 30, 50, 100, 500]:
        sa, sb = set(da.head(k).index), set(db.head(k).index)
        rec[f"top{k}_overlap"] = len(sa & sb)
        rec[f"top{k}_jaccard"] = round(len(sa & sb) / len(sa | sb), 3)
    shared = sorted(set(da.index) & set(db.index))
    if len(shared) >= 5:
        rho = spearmanr(da.loc[shared, "logit"], db.loc[shared, "logit"]).correlation
        rec["shared_n"] = len(shared); rec["logit_spearman_shared"] = round(float(rho), 3)
    pairs.append(rec)
pd.DataFrame(pairs).to_csv(os.path.join(tab_dir, "clean_drug_overlap.csv"), index=False)

# within-signature direction correlation on common compounds
within = []
for base in ["CSCC_meta", "ADC_meta_v2_clean", "GSE145372_external"]:
    a = base + "_Tumor_vs_Normal"; b = base + "_Normal_vs_Tumor"
    if a in res and b in res:
        da, db = res[a], res[b]
        shared = sorted(set(da.index) & set(db.index))
        rho = spearmanr(da.loc[shared, "logit"], db.loc[shared, "logit"]).correlation if len(shared) > 5 else np.nan
        within.append({"signature": base, "shared_n": len(shared), "tumor_vs_normal_vs_reverse_logit_spearman": round(float(rho), 3)})
pd.DataFrame(within).to_csv(os.path.join(tab_dir, "clean_drug_direction_correlation.csv"), index=False)
print(pd.DataFrame(rows)[["signature", "top1", "top1_logit"]].to_string(index=False))
print("\nOverlap:")
print(pd.DataFrame(pairs)[["signature_A", "signature_B", "top30_overlap", "top100_overlap", "logit_spearman_shared"]].to_string(index=False))
print("\nWithin direction:")
print(pd.DataFrame(within).to_string(index=False))