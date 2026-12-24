# -*- coding: utf-8 -*-
import os
import math
import pandas as pd
import numpy as np

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮"
RES = os.path.join(ROOT, "results")
OUT = os.path.join(ROOT, "results")
os.makedirs(OUT, exist_ok=True)

genes = [x.strip().upper() for x in open(os.path.join(ROOT, "..", "巨胞饮相关基因列表.txt"), encoding="utf-8-sig") if x.strip()]
genes = list(dict.fromkeys(genes))

cscc = pd.read_csv(os.path.join(RES, "GEO_CSCC_meta_110MP.csv"))
adc = pd.read_csv(os.path.join(RES, "GEO_ADC_meta_110MP.csv"))
bulk = cscc.merge(adc, on="gene", how="outer", suffixes=("_CSCC", "_ADC"))

cox = pd.read_csv(os.path.join(RES, "TCGA_CESC_110MP_perSD_Cox.csv"))
cox["key"] = cox["histology"].str[:3].str.upper() + "_" + cox["endpoint"]
coxw = cox.pivot_table(index="gene", columns="key", values=["HR_per_SD", "P", "FDR"], aggfunc="first")
coxw.columns = [f"TCGA_{a}_{b}" for a, b in coxw.columns]
coxw = coxw.reset_index()

sc_s = pd.read_csv(os.path.join(RES, "scRNA_TAM_110MP_evidence_CSCC.csv"))
sc_a = pd.read_csv(os.path.join(RES, "scRNA_TAM_110MP_evidence_ADC.csv"))
sc_s = sc_s.add_prefix("CSCC_").rename(columns={"CSCC_gene": "gene"})
sc_a = sc_a.add_prefix("ADC_").rename(columns={"ADC_gene": "gene"})

m = pd.DataFrame({"gene": genes})
m = m.merge(bulk, on="gene", how="left")
m = m.merge(coxw, on="gene", how="left")
m = m.merge(sc_s.drop(columns=[c for c in sc_s.columns if c.endswith("_dataset")]), on="gene", how="left")
m = m.merge(sc_a.drop(columns=[c for c in sc_a.columns if c.endswith("_dataset")]), on="gene", how="left")

# Evidence flags (transparent, pre-specified):
# Bulk: meta P<0.05 and up in tumor; high confidence FDR_meta<0.1.
# Survival: CSCC OS HR>1 & FDR<0.2; supportive PFS/DSS HR>1.
# TAM: CSCC tumor macrophages pct>=20%, MPscore rho>0.2, MP-high marker padj<0.05 & logFC>0.25.
m["bulk_CSCC_up_P05"] = (m["meta_logFC_CSCC"] > 0) & (m["meta_P_CSCC"] < 0.05)
m["bulk_CSCC_up_FDR10"] = (m["meta_logFC_CSCC"] > 0) & (m["FDR_meta_CSCC"] < 0.1)
m["bulk_ADC_up_P05"] = (m["meta_logFC_ADC"] > 0) & (m["meta_P_ADC"] < 0.05)
m["bulk_ADC_up_FDR10"] = (m["meta_logFC_ADC"] > 0) & (m["FDR_meta_ADC"] < 0.1)
m["TCGA_CSCC_OS_risk_FDR20"] = (m["TCGA_HR_per_SD_SQU_OS"] > 1) & (m["TCGA_FDR_SQU_OS"] < 0.2)
m["TCGA_CSCC_OS_risk_P05"] = (m["TCGA_HR_per_SD_SQU_OS"] > 1) & (m["TCGA_P_SQU_OS"] < 0.05)
m["TCGA_CSCC_PFS_risk_P05"] = (m["TCGA_HR_per_SD_SQU_PFS"] > 1) & (m["TCGA_P_SQU_PFS"] < 0.05)
m["TCGA_CSCC_DSS_risk_P05"] = (m["TCGA_HR_per_SD_SQU_DSS"] > 1) & (m["TCGA_P_SQU_DSS"] < 0.05)
m["TCGA_ADC_OS_risk_FDR20"] = (m["TCGA_HR_per_SD_ADE_OS"] > 1) & (m["TCGA_FDR_ADE_OS"] < 0.2)
m["TAM_CSCC_evidence"] = (m["CSCC_pct_expr_tumor"] >= 20) & (m["CSCC_MPscore_rho_tumor"] > 0.2) & (m["CSCC_MP_high_marker_padj"] < 0.05) & (m["CSCC_MP_high_marker_logFC"] > 0.25)
m["TAM_ADC_evidence"] = (m["ADC_pct_expr_tumor"] >= 20) & (m["ADC_MPscore_rho_tumor"] > 0.2) & (m["ADC_MP_high_marker_padj"] < 0.05) & (m["ADC_MP_high_marker_logFC"] > 0.25)
m["TAM_both"] = m["TAM_CSCC_evidence"] & m["TAM_ADC_evidence"]

# Evidence count: bulk CSCC up + TCGA CSCC OS risk + TAM CSCC
m["n_layers_CSCC"] = m[["bulk_CSCC_up_P05", "TCGA_CSCC_OS_risk_FDR20", "TAM_CSCC_evidence"]].sum(axis=1)
m["n_layers_CSCC_strict"] = m[["bulk_CSCC_up_P05", "TCGA_CSCC_OS_risk_P05", "TAM_CSCC_evidence"]].sum(axis=1)
m["core_CSCC_3of3"] = (m["n_layers_CSCC"] == 3)
m["core_CSCC_3of3_strict"] = (m["n_layers_CSCC_strict"] == 3)
# ADC count uses bulk ADC + TCGA ADC OS + TAM ADC
m["n_layers_ADC"] = m[["bulk_ADC_up_P05", "TCGA_ADC_OS_risk_FDR20", "TAM_ADC_evidence"]].sum(axis=1)
m["core_ADC_3of3"] = (m["n_layers_ADC"] == 3)

m.to_csv(os.path.join(OUT, "integrated_110MP_evidence_matrix.csv"), index=False)

cols = ["gene", "meta_logFC_CSCC", "meta_P_CSCC", "FDR_meta_CSCC", "meta_logFC_ADC", "meta_P_ADC", "FDR_meta_ADC",
        "TCGA_HR_per_SD_SQU_OS", "TCGA_P_SQU_OS", "TCGA_FDR_SQU_OS", "TCGA_HR_per_SD_SQU_PFS", "TCGA_P_SQU_PFS", "TCGA_HR_per_SD_SQU_DSS", "TCGA_P_SQU_DSS",
        "CSCC_pct_expr_tumor", "CSCC_MPscore_rho_tumor", "CSCC_MP_high_marker_logFC", "CSCC_MP_high_marker_padj",
        "ADC_pct_expr_tumor", "ADC_MPscore_rho_tumor", "ADC_MP_high_marker_logFC", "ADC_MP_high_marker_padj",
        "n_layers_CSCC", "n_layers_ADC"]
focus = ["ITGB1","ITGB3","PIK3CA","ARPC1B","ARPC5","ACTR2","ACTR3","ARPC4","CDC42","WASF2","CYFIP1","NRP1","TFEB","ELMO1","HIF1A","IRF8","PRKAA2","MYC","RAB34","MICAL2","ARF6","RAB5A","RAB10","WNK1","ITGAV","PLD2","MARK3"]
print("Core CSCC 3/3:", m.loc[m.core_CSCC_3of3, "gene"].tolist())
print("Core CSCC 3/3 strict:", m.loc[m.core_CSCC_3of3_strict, "gene"].tolist())
print("Core ADC 3/3:", m.loc[m.core_ADC_3of3, "gene"].tolist())
print("\nFocus gene table:")
print(m[m.gene.isin(focus)][cols].sort_values(["n_layers_CSCC", "TCGA_P_SQU_OS"], ascending=[False, True]).to_string(index=False))
print("\nTop CSCC 2/3 by OS P:")
print(m[m.n_layers_CSCC >= 2].sort_values("TCGA_P_SQU_OS")[cols].head(25).to_string(index=False))