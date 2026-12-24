# -*- coding: utf-8 -*-
import os
import pandas as pd

base = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\results"
rows = []

b = pd.read_csv(os.path.join(base, "GEO_bulk_limma_110MP_all.csv"))
for _, r in b[b["gene"] == "ITGB1"].iterrows():
    rows.append(dict(layer="GEO bulk", dataset=r["gse"], metric="log2FC tumor vs normal",
                     estimate=round(float(r["logFC"]), 4),
                     ci_low=round(float(r["logFC"]) - 1.96 * float(r["SE"]), 4),
                     ci_high=round(float(r["logFC"]) + 1.96 * float(r["SE"]), 4),
                     p=r["P.Value"], fdr=r["FDR_110"], note=r["comparison"]))

m = pd.read_csv(os.path.join(base, "GEO_CSCC_meta_110MP.csv"))
r = m[m["gene"] == "ITGB1"].iloc[0]
rows.append(dict(layer="GEO bulk meta", dataset="CSCC meta (k=2)", metric="meta log2FC",
                 estimate=round(float(r["meta_logFC"]), 4),
                 ci_low=round(float(r["meta_logFC"]) - 1.96 * float(r["meta_SE"]), 4),
                 ci_high=round(float(r["meta_logFC"]) + 1.96 * float(r["meta_SE"]), 4),
                 p=r["meta_P"], fdr=r["FDR_meta"], note=r["datasets"]))

ma = pd.read_csv(os.path.join(base, "GEO_ADC_meta_110MP.csv"))
ra = ma[ma["gene"] == "ITGB1"].iloc[0]
rows.append(dict(layer="GEO bulk meta", dataset="ADC (k=1, GSE145372)", metric="meta log2FC",
                 estimate=round(float(ra["meta_logFC"]), 4),
                 ci_low=round(float(ra["meta_logFC"]) - 1.96 * float(ra["meta_SE"]), 4),
                 ci_high=round(float(ra["meta_logFC"]) + 1.96 * float(ra["meta_SE"]), 4),
                 p=ra["meta_P"], fdr=ra["FDR_meta"], note=ra["datasets"]))

c = pd.read_csv(os.path.join(base, "TCGA_CESC_110MP_perSD_Cox.csv"))
for _, r in c[c["gene"] == "ITGB1"].iterrows():
    rows.append(dict(layer="TCGA survival", dataset=str(r["histology"]) + " " + str(r["endpoint"]),
                     metric="HR per 1 SD", estimate=round(float(r["HR_per_SD"]), 3),
                     ci_low=round(float(r["CI_low"]), 3), ci_high=round(float(r["CI_high"]), 3),
                     p=r["P"], fdr=r["FDR"], note="n=%d, events=%d" % (r["n"], r["events"])))

for ds in ["CSCC", "ADC"]:
    t = pd.read_csv(os.path.join(base, "scRNA_TAM_110MP_evidence_%s.csv" % ds))
    for _, r in t[t["gene"] == "ITGB1"].iterrows():
        rows.append(dict(layer="scRNA TAM", dataset=ds, metric="pct expression tumor macrophages",
                         estimate=round(float(r["pct_expr_tumor"]), 2), ci_low="", ci_high="", p="", fdr="",
                         note="control=%.2f%%; pseudobulk log2FC=%.3f" % (r["pct_expr_control"], r["pseudobulk_log2FC_tumor_vs_control"])))
        rows.append(dict(layer="scRNA TAM", dataset=ds, metric="MP_Score Spearman rho",
                         estimate=round(float(r["MPscore_rho_tumor"]), 3), ci_low="", ci_high="",
                         p=r["MPscore_P_tumor"], fdr="", note="tumor macrophages"))
        rows.append(dict(layer="scRNA TAM", dataset=ds, metric="MP-high marker logFC",
                         estimate=round(float(r["MP_high_marker_logFC"]), 3), ci_low="", ci_high="",
                         p=r["MP_high_marker_padj"], fdr="",
                         note="pct high=%.1f%%, low=%.1f%%" % (r["MP_high_marker_pct_high"] * 100, r["MP_high_marker_pct_low"] * 100)))

pd.DataFrame(rows).to_csv(os.path.join(base, "ITGB1_key_evidence_summary.csv"), index=False, encoding="utf-8-sig")
print("saved", len(rows))