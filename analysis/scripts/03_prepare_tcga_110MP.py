# -*- coding: utf-8 -*-
import gzip
import os
import pandas as pd

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮"
OUT = os.path.join(ROOT, "data", "TCGA")
os.makedirs(OUT, exist_ok=True)
EXPR = r"E:\宫颈腺癌sceqtl\6.TCGA_PRMT2验证\data\CESC_HiSeqV2.gz"
CLIN = r"E:\hsil\论文决定后续分析数据\6.预后分析\data\TCGA_CESC_prognosis_analysis.csv"

genes = [x.strip().upper() for x in open(os.path.join(ROOT, "..", "巨胞饮相关基因列表.txt"), encoding="utf-8-sig") if x.strip()]
genes = list(dict.fromkeys(genes))

expr = pd.read_csv(EXPR, sep="\t", index_col=0)
print("expr shape", expr.shape)
found = [g for g in genes if g in expr.index]
print("found", len(found), "missing", [g for g in genes if g not in expr.index])
e = expr.loc[found].T
e.index.name = "sampleId"

cl = pd.read_csv(CLIN)
cl = cl.drop(columns=[c for c in ["ORMDL3", "PPFIBP2", "CDC42"] if c in cl.columns])
cl = cl[cl["histology"].isin(["Squamous", "Adeno"])].copy()
cl = cl.drop_duplicates("sampleId")
m = cl.merge(e, left_on="sampleId", right_index=True, how="inner")
print("merged", m.shape, m["histology"].value_counts().to_dict())
print(m.groupby("histology")[["OS_event","PFS_event","DSS_event"]].sum().to_string())
m.to_csv(os.path.join(OUT, "TCGA_CESC_110MP_clinical_expr.csv"), index=False)

# also save expression matrix only
m[["sampleId", "histology"] + found].to_csv(os.path.join(OUT, "TCGA_CESC_110MP_expr_wide.csv"), index=False)