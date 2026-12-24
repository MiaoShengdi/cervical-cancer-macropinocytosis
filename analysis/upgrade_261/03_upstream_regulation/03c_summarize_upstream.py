# 03c_summarize_upstream.py
import os
import numpy as np
import pandas as pd

base = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/03_upstream_regulation/results"
out = os.path.join(os.path.dirname(base), "tables"); os.makedirs(out, exist_ok=True)

ev = pd.read_csv(os.path.join(base, "upstream_curated_evidence_all.csv"))
ev = ev[ev.gene != ev.target].copy()
direct = pd.read_csv(os.path.join(base, "DoRothEA_direct_TF_for_targets.csv"))
direct_map = {r.target: [x for x in str(r.direct_DoRothEA_TF).split(";") if x and x != "nan"] for r in direct.itertuples()}

pairs = [
    ("ITGB1", "CSCC", "SCC"),
    ("ARPC1B", "ADC", "ADC"),
    ("ACTR2", "ADC", "ADC"),
    ("ITGB1", "ADC", "ADC"),
    ("ARPC1B", "CSCC", "SCC"),
    ("ACTR2", "CSCC", "SCC"),
]
rows = []
for target, subtype_label, sc_label in pairs:
    tc = pd.read_csv(os.path.join(base, f"TCGA_{subtype_label}_TF_{target}_cor.csv"))
    sc = pd.read_csv(os.path.join(base, f"scTAM_{sc_label}_TF_{target}_cor.csv"))
    tc = tc.rename(columns={"spearman_rho": "rho_TCGA", "P": "P_TCGA", "FDR": "FDR_TCGA"})
    sc = sc.rename(columns={"spearman_rho": "rho_scTAM", "P": "P_scTAM", "FDR": "FDR_scTAM"})
    tf = tc.merge(sc[["tf", "rho_scTAM", "P_scTAM", "FDR_scTAM"]], on="tf", how="outer")
    tf["target"] = target; tf["subtype"] = subtype_label; tf["category"] = "TF_activity"
    tf["direct_DoRothEA"] = tf.tf.isin(direct_map.get(target, []))
    tf["consistent_sign"] = np.sign(np.nan_to_num(tf.rho_TCGA)) == np.sign(np.nan_to_num(tf.rho_scTAM))
    tf["n_support"] = (tf.FDR_TCGA < 0.05).astype(int) + (tf.FDR_scTAM < 0.05).astype(int) + tf.direct_DoRothEA.astype(int)
    for r in tf.itertuples():
        rows.append({"target": target, "subtype": subtype_label, "category": "TF_activity", "gene": r.tf,
                     "direct_DoRothEA": bool(r.direct_DoRothEA),
                     "rho_TCGA": r.rho_TCGA, "FDR_TCGA": r.FDR_TCGA, "P_TCGA": r.P_TCGA,
                     "rho_scTAM": r.rho_scTAM, "FDR_scTAM": r.FDR_scTAM, "P_scTAM": r.P_scTAM,
                     "consistent_sign": bool(r.consistent_sign) if not (pd.isna(r.rho_TCGA) or pd.isna(r.rho_scTAM)) else False,
                     "n_support": int(r.n_support)})
    # curated partners/regulators/ECM: TCGA rows labelled CSCC/ADC, scTAM rows labelled SCC/ADC
    cur_tc = ev[(ev.target == target) & (ev.subtype == subtype_label) & (ev.source == "TCGA_CESC")].copy()
    cur_sc = ev[(ev.target == target) & (ev.subtype == sc_label) & (ev.source == "scTAM_macrophage")].copy()
    for g in sorted(set(cur_tc.gene) | set(cur_sc.gene)):
        d = {"target": target, "subtype": subtype_label, "gene": g}
        a = cur_tc[cur_tc.gene == g]
        b = cur_sc[cur_sc.gene == g]
        if len(a):
            r = a.iloc[0]; d.update({"rho_TCGA": r.spearman_rho, "P_TCGA": r.P, "FDR_TCGA": r.FDR, "category": r.category})
        if len(b):
            r = b.iloc[0]; d.update({"rho_scTAM": r.spearman_rho, "P_scTAM": r.P, "FDR_scTAM": r.FDR, "category": r.category})
        d["direct_DoRothEA"] = False
        d["consistent_sign"] = (np.sign(d.get("rho_TCGA", np.nan)) == np.sign(d.get("rho_scTAM", np.nan))) if ("rho_TCGA" in d and "rho_scTAM" in d) else False
        d["n_support"] = int(d.get("FDR_TCGA", 1) < 0.05) + int(d.get("FDR_scTAM", 1) < 0.05) + 1  # +1 curated prior
        rows.append(d)
allc = pd.DataFrame(rows)
# Fill missing columns
for c in ["direct_DoRothEA", "rho_TCGA", "FDR_TCGA", "P_TCGA", "rho_scTAM", "FDR_scTAM", "P_scTAM", "consistent_sign", "n_support"]:
    if c not in allc.columns:
        allc[c] = np.nan
allc = allc[["target", "subtype", "category", "gene", "direct_DoRothEA", "rho_TCGA", "P_TCGA", "FDR_TCGA",
             "rho_scTAM", "P_scTAM", "FDR_scTAM", "consistent_sign", "n_support"]]
allc = allc.sort_values(["target", "subtype", "n_support", "FDR_scTAM", "FDR_TCGA"], ascending=[True, True, False, True, True])
allc.to_csv(os.path.join(out, "upstream_candidates.csv"), index=False)
print("rows", len(allc))
for target, subtype_label in [("ITGB1", "CSCC"), ("ARPC1B", "ADC"), ("ACTR2", "ADC")]:
    sub = allc[(allc.target == target) & (allc.subtype == subtype_label)]
    sub = sub.sort_values(["n_support", "FDR_TCGA"], ascending=[False, True]).head(25)
    print("\n===", target, subtype_label, "===")
    print(sub[["category", "gene", "direct_DoRothEA", "rho_TCGA", "FDR_TCGA", "rho_scTAM", "FDR_scTAM", "consistent_sign", "n_support"]].to_string(index=False))