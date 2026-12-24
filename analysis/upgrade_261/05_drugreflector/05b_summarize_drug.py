# 05b_summarize_drug.py
import os
import glob
import pandas as pd

base = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/05_drugreflector"
res = os.path.join(base, "results")
out = os.path.join(base, "tables"); os.makedirs(out, exist_ok=True)


def load(f):
    d = pd.read_csv(f, skiprows=[1])
    d = d.rename(columns={"Unnamed: 0": "compound"})
    d = d[["compound", "rank", "logit", "prob"]].sort_values("rank").reset_index(drop=True)
    return d


manifest = {
    "CSCC_meta_Tumor_vs_Normal": "CSCC meta (4 cohorts) Tumor vs Normal",
    "CSCC_meta_Normal_vs_Tumor": "CSCC meta (4 cohorts) Normal vs Tumor",
    "CSCC_Tumor_vs_Normal": "CSCC ComBat merged Tumor vs Normal",
    "ADC_meta_Tumor_vs_Normal": "ADC meta (GSE39001+GSE6473+GSE145372) Tumor vs Normal",
    "ADC_meta_Normal_vs_Tumor": "ADC meta Normal vs Tumor",
    "ADC_GSE145372_Tumor_vs_Normal": "ADC GSE145372 Tumor vs Normal",
    "ADC_GSE145372_Normal_vs_Tumor": "ADC GSE145372 Normal vs Tumor",
    "ADC_Tumor_vs_Normal": "ADC ComBat merged Tumor vs Normal",
}
rows = []
for name, desc in manifest.items():
    fp = os.path.join(res, f"{name}_results.csv")
    if not os.path.exists(fp):
        continue
    d = load(fp)
    d["signature"] = name
    d["description"] = desc
    d.to_csv(os.path.join(out, f"{name}_all500.csv"), index=False)
    d.head(30).to_csv(os.path.join(out, f"{name}_top30.csv"), index=False)
    rows.append({"signature": name, "description": desc, "n_compounds": len(d),
                 "top1": d.compound.iloc[0], "top1_logit": d.logit.iloc[0],
                 "top10": ";".join(d.compound.head(10).tolist())})
pd.DataFrame(rows).to_csv(os.path.join(out, "drugreflector_runs_summary.csv"), index=False)
print(pd.DataFrame(rows).to_string(index=False))

# consistency table
def top_set(name, k=100):
    return set(load(os.path.join(res, f"{name}_results.csv")).head(k).compound)

cons = []
for a, b in [
    ("ADC_meta_Tumor_vs_Normal", "ADC_GSE145372_Tumor_vs_Normal"),
    ("ADC_meta_Normal_vs_Tumor", "ADC_GSE145372_Normal_vs_Tumor"),
    ("CSCC_meta_Tumor_vs_Normal", "CSCC_meta_Normal_vs_Tumor"),
    ("ADC_meta_Tumor_vs_Normal", "ADC_meta_Normal_vs_Tumor"),
    ("CSCC_meta_Normal_vs_Tumor", "ADC_meta_Normal_vs_Tumor"),
    ("CSCC_meta_Tumor_vs_Normal", "ADC_meta_Tumor_vs_Normal"),
]:
    for k in [30, 50, 100]:
        cons.append({"signature_A": a, "signature_B": b, "top_k": k,
                     "overlap": len(top_set(a, k) & top_set(b, k))})
pd.DataFrame(cons).to_csv(os.path.join(out, "drugreflector_top_overlap.csv"), index=False)
print(pd.DataFrame(cons).query("top_k==100").to_string(index=False))