# -*- coding: utf-8 -*-
"""Final verification for the v44 submission package."""
import os, re, hashlib, zipfile, py_compile, sys, csv
from docx import Document
from openpyxl import load_workbook
import pandas as pd

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v44_high_density"
MAIN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v44_strict.docx")
CN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v44_中文阅读版.docx")
XLSX = os.path.join(ROOT, "Supplementary_Tables_v44.xlsx")
README = os.path.join(ROOT, "README_v44.md")
REPORT = os.path.join(ROOT, "Review_Report_v43_to_v44.docx")
MANIFEST = os.path.join(ROOT, "CODE_MANIFEST_v44.csv")
ZIP = os.path.join(ROOT, "v44_high_density_package.zip")
fails = []

def check(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        fails.append(msg)

def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()

check(os.path.exists(MAIN), "main docx exists")
check(os.path.exists(CN), "Chinese reading docx exists")
check(os.path.exists(XLSX), "supplementary workbook exists")
doc = Document(MAIN)
ps = [p.text.strip() for p in doc.paragraphs if p.text.strip()]
full = "\n".join(ps)
full_all = full + "\n" + "\n".join(c.text for t in doc.tables for r in t.rows for c in r.cells)
check(ps[1].startswith("An evidence-grading audit of macropinocytosis-related candidates in cervical cancer"), "title present")
check("Simple Summary" not in full and "Received:" not in full, "no Simple Summary or Received placeholder")
abs_txt = next(x for x in ps if x.startswith("Abstract:")).replace("Abstract:", "").strip()
aw = len(abs_txt.split())
check(aw == 196, f"abstract length {aw} == 196")
# criterion (iii) unification and no spatial criterion leftovers
check("independent GSE44001 adjusted DFS" in full or "GSE44001 adjusted DFS" in full, "criterion (iii) is GSE44001 adjusted DFS")
for bad in ["or robust malignant-cell spatial signal", "spatial three-branch", "GSE44001 DFS or", "DFS or robust", "or spatial signal"]:
    check(bad not in full_all, f"no spatial-or-DFS criterion wording: {bad}")
check("No candidate met criteria (i)–(iii) together" in abs_txt, "abstract 0/9 wording precise")
check("single-section spatial estimates are descriptive and are not criterion inputs" in full_all.lower(), "spatial estimates declared descriptive/non-criterion")
check("2/(50+1) = 0.0392" in full and "five nominal two-sided tests all attained this floor" in full, "matched-control empirical P floor disclosed in main text")
check("2.1 × 10⁻¹¹" in full and "6.9 × 10⁻⁷" in full and "9.1 × 10⁻¹¹" not in full and "2.2 × 10⁻⁶" not in full.replace("P = 2.2 × 10⁻⁶",""), "miRNA FDR updated to pairwise-complete values")
check("−0.285 to −0.0002" in full, "ACTR2 spatial range -0.0002")
check("+0.17 to +0.834" in full, "ARPC1B cell-type range +0.834")
check("217 CSCC" in full and "41 ADC" in full and "217 informative" in full, "zero-time censored survival sets 217/41")
check("1.488–1.687" in full and "HR 1.488–1.687" in full and "1.486" not in full and "1.684" not in full, "ITGB1 TME sensitivity HR range updated")
check("In GSE44001 adjustment sensitivity" in full and "Table S49" in full and "Table S50" in full, "GSE44001 sensitivity and S49/S50 cited")
check("n_m,d × n_n,d/(n_m,d + n_n,d)" in full and "logistic model of malignancy on standardized log nCount" in full and "log nCount, log nFeature and decile indicators" in full, "Methods 5.5 formulas and covariates explicit")
check("Table 1" in full_all and "14 patients with diameter 0" in full_all and "n = 286" in full_all, "GSE44001 diameter-0 sensitivity described")
# estimator labels and values
check("Restricted depth-overlap WLS" in full or "restricted depth-overlap WLS" in full, "restricted depth-overlap WLS labelled")
check("restricted depth-overlap WLS gave +0.239 (95% CI 0.147–0.329)" in full, "MPscore restricted depth-overlap WLS value")
check("restricted depth-overlap WLS (−0.147, 95% CI −0.246 to −0.054)" in full, "ITGB1 restricted depth-overlap WLS value")
check("restricted depth-overlap WLS (−0.406, 95% CI −0.504 to −0.310)" in full, "ARPC1B restricted depth-overlap WLS value")
check("restricted depth-overlap WLS (−0.201, 95% CI −0.301 to −0.105)" in full, "ACTR2 restricted depth-overlap WLS value")
check("not significant in either restricted model" not in full, "old ACTR2 'either restricted model' removed")
check("not significant in either the harmonic or the decile-fixed-effect OLS model" in full, "ACTR2 phrase precise")
check("Restricting to deciles 2–7" in full and "PARD6B +0.105 (95% CI 0.024–0.188)" in full and "MPscore +0.177 (0.100–0.256)" in full, "deciles 2-7 sensitivity in text")
# cohort counting and Table 1
check("GPL6244 added as a fourth cohort for ITGB1, SLC38A7 and DHODH and as a third cohort for PARD6B" in full_all, "Table 1 cohort counts corrected")
check("platform-sensitivity matrix 82/43" in full_all and "GPL6244 18/5 replaces GPL201 29/12" in full_all, "Table 1 sample size matrix explicit")
check("PARD6B was the third cohort" in full or "third cohort for PARD6B" in full_all, "PARD6B third cohort wording")
check("PARD6B was the fourth cohort" not in full_all and "fourth cohort ... PARD6B" not in full_all, "old PARD6B fourth-cohort phrase absent")
# methylation, S6, S48, conclusion / Table 2
check("163 annotated probes, of which 115 were promoter probes" in full, "methylation 163/115 wording")
check("failed criteria (i)–(iii)" in full_all, "Table 2/Conclusion failure criteria precise")
check("failed (i), including criteria (ii)–(iii)" not in full_all, "old Table 2 overall row absent")
check("S1–S50" in full and "Table S48" in full and "Table S49" in full and "Table S50" in full and "Table S6" in full, "S1-S50 and S48/S49/S50/S6 cited")
for s in ["Table S1", "Table S31", "Table S32", "Table S38", "Tables S42 and S43", "Tables S44–S46", "Table S47", "Table S49", "Table S50"]:
    check(s in full, f"main text cites {s}")
banned = [r"\bv4[0-4]\b", r"withdrawn", r"four-stage", r"in-house", r"During revision", r"has been corrected", r"was corrected", r"corrected n = 250",
          r"no DOI", r"previously reported", r"earlier version", r"previous n = 259", r"accounting error", r"all predefined criteria", r"prespecified level"]
for pat in banned:
    check(re.search(pat, full, flags=re.I) is None, f"no internal/revision wording: {pat}")
DOI = "https://doi.org/10.5281/zenodo.25665980"
check(DOI in full, "main text contains Zenodo concept DOI")
check(full.count("10.5281/zenodo.25665980") >= 3, f"main text Zenodo DOI occurrences = {full.count('10.5281/zenodo.25665980')}")
check("https://github.com/MiaoShengdi/cervical-cancer-macropinocytosis" in full, "main text contains GitHub URL")
check("archived in Zenodo" in full, "Code/Data Availability describe Zenodo archive")
ri = ps.index("References")
refs = [x for x in ps[ri + 1:] if re.match(r"^\d+\.\s", x)]
check(len(refs) == 28, f"references = {len(refs)}")
check(len(doc.tables) == 3, f"tables = {len(doc.tables)}")
check(len(doc.inline_shapes) == 7, f"inline figures = {len(doc.inline_shapes)}")
t1, t2 = doc.tables[0], doc.tables[1]
check(len(t1.rows) == 11 and len(t1.columns) == 4, f"Table 1 shape {len(t1.rows)}x{len(t1.columns)}")
check(len(t2.rows) == 6 and len(t2.columns) == 5, f"Table 2 shape {len(t2.rows)}x{len(t2.columns)}")
t2txt = "\n".join(c.text for r in t2.rows for c in r.cells)
for gene in ["GSK3B", "ARPC1B", "PIK3CA", "ITGB1", "SLC38A7", "ARPC5", "PARD6B", "CTNNB1", "DHODH", "ACTR2"]:
    check(gene in t2txt, f"Table 2 contains {gene}")
check("0/9 met (i)–(iii) together" in t2txt, "Table 2 overall verdict 0/9")
check("PARD6B (no discovery probe)" in t2txt, "Table 2 PARD6B criterion ii not testable")
check("PARD6B" in t2.rows[3].cells[1].text, "Table 2 PARD6B passes criterion iii")
check("GSK3B, ARPC5 (nominal)" in t2.rows[2].cells[1].text, "Table 2 criterion ii pass list")
check("failed criteria (i)–(iii)" in t2.rows[5].cells[4].text, "Table 2 Overall row precise")

emb = []
for rel in doc.part.rels.values():
    if "image" in rel.reltype:
        emb.append(hashlib.md5(rel.target_part.blob).hexdigest())
figs = []
for n in ["Fig1_study_design_bulk.png", "Fig2_TCGA_multiomics_survival.png", "Fig3_public_single_cell.png",
          "Fig4_protein_external_validation.png", "Fig5_spatial_transcriptomics.png", "Fig6_epithelial_sensitivity.png",
          "Fig7_independent_spatial_validation.png"]:
    p = os.path.join(ROOT, "figures_main", n)
    check(os.path.exists(p), f"figure exists {n}")
    figs.append(md5(p))
check(all(f in emb for f in figs), "all Fig1-Fig7 images embedded byte-for-byte")
for ext in ["png", "pdf"]:
    p = os.path.join(ROOT, "figures_supp", f"Supplementary_Figure_S2_nine_gene_audit.{ext}")
    check(os.path.exists(p), f"Suppl Fig S2 {ext} exists")

# Chinese reading version
cn = Document(CN)
cnps = [p.text.strip() for p in cn.paragraphs if p.text.strip()]
cntext = "\n".join(cnps)
cntext_all = cntext + "\n" + "\n".join(c.text for t in cn.tables for r in t.rows for c in r.cells)
for pat in ["本次修稿", "撤下", "早期版本", "上一版本", "修稿期间", "更正后的", "四阶段", "译自 v43", "译自 v42", "两个受限模型均不显著", "全部预设标准", "全部预设验证标准", "−0.000，", "FDR 9.1 × 10⁻¹¹", "FDR 2.2 × 10⁻⁶", "1.486", "1.684"]:
    check(pat not in cntext, f"Chinese reading version clean: {pat}")
check("译自 v44" in cntext and "与 v44 一致" in cntext, "Chinese reading version version note v44")
check("2.1 × 10⁻¹¹" in cntext and "6.9 × 10⁻⁷" in cntext and "−0.0002" in cntext, "Chinese miRNA FDR and ACTR2 range updated")
check("217 例可评估" in cntext and "41 例可评估" in cntext and "表 S49" in cntext and "表 S50" in cntext, "Chinese survival sets and S49/S50 updated")
check("2/(50+1) = 0.0392" in cntext, "Chinese matched-control P floor")
check("n_m,d × n_n,d/(n_m,d + n_n,d)" in cntext, "Chinese harmonic weight formula")
check("没有候选基因同时达到标准（i）–（iii）" in cntext, "Chinese abstract 0/9 wording")
check("限定于十分位 2–7（排除第 8 十分位）时，PARD6B 为 +0.105" in cntext and "MPscore 为 +0.177（0.100–0.256）" in cntext, "Chinese deciles 2-7 sensitivity")
check("在调和或十分位固定效应 OLS 模型中均不显著" in cntext, "Chinese ACTR2 restricted model wording")
check("全切片深度校正十分位固定效应 OLS 估计为 +0.262" in cntext, "Chinese Fig6 caption all-spot OLS")
check("第三队列" in cntext and "第四队列" in cntext, "Chinese cohort counts")
check("115 个启动子探针" in cntext or "115" in cntext, "Chinese promoter probe count")
check("ITGB1、ARPC1B、SLC38A7 和 DHODH 未通过标准（i）–（iii）" in cntext, "Chinese conclusion criteria precise")
check("标准（i）–（iii）均未通过" in cntext_all, "Chinese Table 2 Overall row precise")
check("10.5281/zenodo.25665980" in cntext, "Chinese reading version contains Zenodo DOI")
check(len(cn.tables) == 3 and len(cn.inline_shapes) == 7, "Chinese reading version tables/figures")
cnrefs = [x for x in cnps[cnps.index("参考文献") + 1:] if re.match(r"^\d+\.\s", x)] if "参考文献" in cnps else []
check(len(cnrefs) == 28, f"Chinese references = {len(cnrefs)}")

# Workbook
wb = load_workbook(XLSX, read_only=True, data_only=True)
names = wb.sheetnames
check(len(names) == 46 and names[0] == "README", f"workbook sheets = {len(names)}")
check(all(len(s) <= 31 for s in names), "all sheet names <= 31 chars")
for bad in ["S8_FourStage_Composition", "S10_Spatial_Controls", "S14_Spatial_Neighbourhood", "S24_FourStage_Matched_Genes", "S27_Reproducibility_Map"]:
    check(bad not in names, f"withdrawn sheet absent {bad}")
for good in ["S2_Weighting_Scheme_Ranges", "S6_Restricted_Epithelial", "S7_Platform_Sensitivity", "S16_MatchedControl_27Tests",
             "S28_Multiplicity_Sensitivity", "S30_Analysis_Set_Accounting", "S31_NineGene_Audit", "S32_NineGene_Spatial",
             "S33_Transcriptome_AllGenes", "S34_MPscore_Distribution_Stats", "S35_SpotType_Depth_Summary", "S36_Restricted_Deciles",
             "S37_GSE44001_NineGene_DFS", "S38_Methylation_Probes", "S39_TCGA_SCC_Markers_n250", "S40_MatchedControl_5Nominal",
             "S41_Platform_Cohorts", "S42_NineGene_Bulk_Platform_LOO", "S43_NineGene_ADC", "S44_NineGene_SingleCell_Summary",
             "S45_NineGene_GSE168652", "S46_NineGene_GSE171894", "S47_NineGene_Restricted_Spatial", "S48_NineGene_Window_Sensitivity", "S49_GSE44001_Adj_Sensitivity", "S50_TCGA_ZeroTime_Censoring"]:
    check(good in names, f"sheet exists {good}")
check(not any(n.endswith("1") and n[:-1] in names for n in names), "no duplicated suffixed sheet names")
readme_txt = "\n".join(str(v) for row in wb["README"].iter_rows(values_only=True) for v in row if v is not None)
for pat in ["v41", "v42", "v43", "v44", "release", "Stale", "Important changes", "replaced"]:
    check(pat.lower() not in readme_txt.lower(), f"README sheet clean: {pat}")
for need in ["10.5281/zenodo.25665980", "https://github.com/MiaoShengdi/cervical-cancer-macropinocytosis",
             "repository authors Jinxin Wu, Shengdi Miao, Yang Liu",
             "independent GSE44001 adjusted DFS P < 0.05",
             "Single-section spatial estimates are descriptive and are not criterion inputs",
             "platform-sensitivity matrix 82/43", "third cohort for PARD6B", "115 promoter probes", "S48", "S49", "S50", "S6", "2/(50+1)", "217 CSCC", "41 ADC", "pairwise-complete miRNA"]:
    check(need in readme_txt, f"README sheet contains: {need}")

d16 = pd.read_excel(XLSX, sheet_name="S16_MatchedControl_27Tests")
check(len(d16) == 27 and int((d16["empirical_p_two_sided"] < 0.05).sum()) == 5, "S16 27 rows, five raw P<0.05")
s1 = pd.read_excel(XLSX, sheet_name="S1_Survival")
check(len(s1) == 47, f"S1 rows = {len(s1)} (20 TCGA + 20 GSE44001 + 7 TME sensitivity)")
tme_rows = s1[s1["analysis_set"].astype(str).str.startswith("D.")].set_index("adjustment")
check(len(tme_rows) == 7 and abs(tme_rows["HR"].min() - 1.488) < 0.002 and abs(tme_rows["HR"].max() - 1.687) < 0.002 and tme_rows["P"].max() < 0.0062, "S1 TME sensitivity 7 rows, HR 1.488-1.687, all P<=0.0061")
check(abs(float(tme_rows.loc["CAF + Macrophage + Cytotoxic", "HR"]) - 1.623) < 0.002, "S1 combined TME model HR 1.623")
check(set(s1[s1["cohort"]=="TCGA-CSCC"]["n"].astype(int)) == {217} and set(s1[s1["cohort"]=="TCGA-ADC"]["n"].astype(int)) == {41}, "S1 TCGA survival n = 217/41")
d6 = pd.read_excel(XLSX, sheet_name="S6_Restricted_Epithelial").set_index("feature")
exp6 = {"MPscore_z": 0.2233, "ITGB1_z": -0.1645, "ARPC1B_z": -0.0547, "ACTR2_z": -0.0565}
for f, val in exp6.items():
    check(abs(float(d6.loc[f, "restricted_unweighted_decile_mean"]) - val) < 1e-4, f"S6 restricted unweighted mean {f} = {val}")
check(abs(float(d6.loc["MPscore_z", "restricted_depth_overlap_beta"]) - 0.2386) < 1e-4, "S6 MPscore restricted depth-overlap WLS = 0.2386")
check(abs(float(d6.loc["ITGB1_z", "restricted_depth_overlap_beta"]) - (-0.1468)) < 1e-4, "S6 ITGB1 restricted depth-overlap WLS = -0.1468")
check(abs(float(d6.loc["ARPC1B_z", "restricted_depth_overlap_beta"]) - (-0.4062)) < 1e-4, "S6 ARPC1B restricted depth-overlap WLS = -0.4062")
check(abs(float(d6.loc["ACTR2_z", "restricted_depth_overlap_beta"]) - (-0.2013)) < 1e-4, "S6 ACTR2 restricted depth-overlap WLS = -0.2013")
check(float(d6.loc["ACTR2_z", "restricted_depth_overlap_ci_high"]) < 0, "S6 ACTR2 depth-overlap WLS CI excludes zero")

d31 = pd.read_excel(XLSX, sheet_name="S31_NineGene_Audit")
check(len(d31) == 10, f"S31 rows = {len(d31)}")
check(set(d31["gene"]) == {"GSK3B", "ARPC1B", "PIK3CA", "ITGB1", "SLC38A7", "ARPC5", "PARD6B", "CTNNB1", "DHODH", "ACTR2"}, "S31 gene set")
d31i = d31.set_index("gene")
check(d31i.loc["GSK3B", "criterion_i"] == "Pass" and d31i.loc["GSK3B", "criterion_ii"] == "Pass (nominal)" and d31i.loc["GSK3B", "criterion_iii"] == "Fail", "S31 GSK3B pass i+ii only")
check(d31i.loc["ARPC5", "criterion_i"] == "Pass" and d31i.loc["ARPC5", "criterion_ii"] == "Pass (nominal)" and d31i.loc["ARPC5", "criterion_iii"] == "Fail", "S31 ARPC5 pass i+ii only")
check(d31i.loc["PARD6B", "criterion_i"] == "Fail" and d31i.loc["PARD6B", "criterion_ii"] == "Not testable" and d31i.loc["PARD6B", "criterion_iii"] == "Pass", "S31 PARD6B pass iii only")
check("not criterion inputs" in str(d31i.loc["PARD6B", "verdict"]), "S31 PARD6B spatial explicitly non-criterion")
check(d31i.loc["PIK3CA", "criterion_i"] == "Pass" and d31i.loc["CTNNB1", "criterion_i"] == "Pass", "S31 PIK3CA/CTNNB1 pass i only")
for g in ["ITGB1", "ARPC1B", "SLC38A7", "DHODH"]:
    check(d31i.loc[g, "criterion_i"] == "Fail" and d31i.loc[g, "criterion_ii"] == "Fail" and d31i.loc[g, "criterion_iii"] == "Fail", f"S31 {g} fails i-iii")
check(all(str(d31i.loc["ACTR2", c]).startswith("Fail") for c in ["criterion_i", "criterion_ii", "criterion_iii"]), "S31 ACTR2 negative worked example")
check((d31["overall"].astype(str).str.contains("Not validated")).sum() == 9 and "Negative worked example" in str(d31i.loc["ACTR2", "overall"]), "S31 overall verdicts")
for g in ["GSK3B", "PARD6B", "ITGB1"]:
    check("GSE44001 adjusted DFS" in str(d31i.loc[g, "verdict"]), f"S31 {g} verdict cites GSE44001 adjusted DFS only")
check(abs(float(d31i.loc["ITGB1", "top_negative_mirna_fdr"]) - 2.147727274730117e-11) < 1e-15, "S31 ITGB1 miRNA FDR pairwise-complete")
check(abs(float(d31i.loc["ARPC1B", "top_negative_mirna_fdr"]) - 6.938795214827176e-07) < 1e-10, "S31 ARPC1B miRNA FDR pairwise-complete")
check(abs(float(d31i.loc["ACTR2", "tcga_cnv_rho"]) - 0.308443) < 1e-4 and abs(float(d31i.loc["ACTR2", "tcga_promoter_methylation_rho"]) - (-0.013782)) < 1e-4, "S31 ACTR2 CNV/methylation recomputed")
check(abs(float(d31i.loc["ACTR2", "tcga_4block_R2"]) - 0.112419) < 1e-4 and abs(float(d31i.loc["ACTR2", "top_negative_mirna_rho"]) - (-0.281679)) < 1e-4, "S31 ACTR2 R2 and miRNA recomputed")

for sh, n in [("S42_NineGene_Bulk_Platform_LOO", 10), ("S43_NineGene_ADC", 10), ("S44_NineGene_SingleCell_Summary", 10), ("S47_NineGene_Restricted_Spatial", 10)]:
    d = pd.read_excel(XLSX, sheet_name=sh)
    check(len(d) == n, f"{sh} rows = {len(d)}")
d47 = pd.read_excel(XLSX, sheet_name="S47_NineGene_Restricted_Spatial").set_index("gene")
check(d47.loc["PARD6B", "restricted_decile_harmonic"] > 0 and d47.loc["PARD6B", "restricted_ci_low"] > 0 and d47.loc["PARD6B", "restricted_ols_p"] < 0.05, "S47 PARD6B positive robust")
d42 = pd.read_excel(XLSX, sheet_name="S42_NineGene_Bulk_Platform_LOO").set_index("gene")
check(int(d42.loc["PARD6B", "primary_k"]) == 2 and int(d42.loc["PARD6B", "sensitivity_k"]) == 3, "S42 PARD6B primary k=2, sensitivity k=3")
for g in ["ITGB1", "SLC38A7", "DHODH"]:
    check(int(d42.loc[g, "primary_k"]) == 3 and int(d42.loc[g, "sensitivity_k"]) == 4, f"S42 {g} primary k=3, sensitivity k=4")
d48 = pd.read_excel(XLSX, sheet_name="S48_NineGene_Window_Sensitivity")
check(d48.shape == (55, 12), f"S48 shape {d48.shape}")
check(d48["gene"].nunique() == 11 and set(d48["window"].astype(str)) == {"2-5", "2-6", "2-7", "2-8", "3-8"}, "S48 11 genes x 5 windows")
check(int(d48.groupby("gene").size().min()) == 5 and int(d48.groupby("gene").size().max()) == 5, "S48 balanced 5 windows per gene")
p48 = d48[d48.gene == "PARD6B"].set_index("window")
check((p48["harmonic"] > 0).all() and (p48["harmonic_ci_low"] > 0).all() and (p48["ols_p"] < 0.01).all(), "S48 PARD6B positive in all windows, CI lower >0, OLS P<0.01")
check(abs(float(p48.loc["2-7", "harmonic"]) - 0.1051) < 1e-4 and abs(float(p48.loc["2-7", "harmonic_ci_low"]) - 0.0244) < 1e-4, "S48 PARD6B 2-7 matches text +0.105 (0.024-0.188)")
m48 = d48[d48.gene == "MPscore"].set_index("window")
check(abs(float(m48.loc["2-7", "harmonic"]) - 0.1767) < 1e-4 and abs(float(m48.loc["3-8", "harmonic"]) - 0.2302) < 1e-4, "S48 MPscore 2-7/3-8 matches text")

d49 = pd.read_excel(XLSX, sheet_name="S49_GSE44001_Adj_Sensitivity")
check(d49.shape == (30, 10), f"S49 shape {d49.shape}")
check(set(d49["model"]) == {"primary_adjusted", "stage_only", "diameter_gt0_adjusted"}, "S49 three models")
p49 = d49[d49.gene == "PARD6B"].set_index("model")
check(abs(float(p49.loc["primary_adjusted", "HR"]) - 1.552) < 0.002 and float(p49.loc["primary_adjusted", "P"]) < 0.001 and float(p49.loc["stage_only", "P"]) < 0.001 and float(p49.loc["diameter_gt0_adjusted", "P"]) < 0.001, "S49 PARD6B robust across models")
a49 = d49[d49.gene == "ARPC1B"].set_index("model")
check(abs(float(a49.loc["stage_only", "P"]) - 0.0472) < 0.002 and float(a49.loc["primary_adjusted", "P"]) > 0.10 and float(a49.loc["diameter_gt0_adjusted", "P"]) > 0.10, "S49 ARPC1B nominal only in stage-only model")
check(int(d49[d49.model=="diameter_gt0_adjusted"]["n"].iloc[0]) == 286, "S49 diameter>0 n=286")
d50 = pd.read_excel(XLSX, sheet_name="S50_TCGA_ZeroTime_Censoring")
check(d50.shape[0] == 22, f"S50 rows = {len(d50)} (2 audit + 20 per-gene)")
aud = d50[d50.record_type=="cohort_audit"].set_index("cohort")
check(int(aud.loc["TCGA-CSCC","n_nonmissing_followup"]) == 227 and int(aud.loc["TCGA-CSCC","zero_time_censored"]) == 10 and int(aud.loc["TCGA-CSCC","informative_n"]) == 217 and int(aud.loc["TCGA-ADC","informative_n"]) == 41, "S50 audit counts 227/10/217 and 43/2/41")
check(float(aud["max_abs_HR_difference"].max()) < 1e-12 and float(aud["max_abs_P_difference"].max()) < 1e-12, "S50 max HR/P differences < 1e-12")
d16raw = d16["empirical_p_two_sided"].astype(float)
nom = d16raw[d16raw < 0.05]
check(len(nom) == 5 and abs(float(nom.min()) - 2/51) < 1e-6 and abs(float(nom.max()) - 2/51) < 1e-6, "S16 five nominal P values all at empirical floor 2/51")
for legacy in ["table_target_multiomics_summary.csv", "table_TME_target_cor.csv", "table_multiomics_variance_decomposition.csv", "table_survival_robustness_v8.csv", "tcga_multivariable_cox_summary.csv", "v41_tcga_9genes_top_negative_mirna.csv"]:
    check(not os.path.exists(os.path.join(ROOT, "source_tables", legacy)), f"legacy source table absent {legacy}")

s28 = pd.read_excel(XLSX, sheet_name="S28_Multiplicity_Sensitivity")
check(len(s28) == 1, "S28 only 27-test family row")
hits = []
for s in wb.sheetnames:
    for row in wb[s].iter_rows(values_only=True):
        for v in row:
            if isinstance(v, str) and re.search(r"\bv4[0-3]\b|withdraw|four-stage|revision|stale", v, flags=re.I):
                hits.append((s, v[:100]))
check(not hits, f"workbook has no internal wording ({len(hits)} hits)")

for p, label in [(README, "README_v43"), (REPORT, "review report"), (MANIFEST, "manifest"), (ZIP, "zip")]:
    check(os.path.exists(p), f"{label} exists")
readme_md = open(README, encoding="utf-8").read()
for need in ["Supplementary_Tables_v44.xlsx", "v44_high_density_package.zip", "46-sheet", "S49", "S50", "115 promoter probes", "third cohort for PARD6B", "82/43", "10.5281/zenodo.25665980", "Jinxin Wu, Shengdi Miao, Yang Liu", "217 informative", "2/(50+1)"]:
    check(need in readme_md, f"README_v44.md contains: {need}")
check(os.path.exists(os.path.join(ROOT, "requirements_freeze.txt")), "requirements_freeze exists")
check(os.path.exists(os.path.join(ROOT, "sessionInfo.txt")), "sessionInfo exists")

bad_compile = []
for f in sorted(os.listdir(os.path.join(ROOT, "code"))):
    if f.endswith(".py"):
        try:
            py_compile.compile(os.path.join(ROOT, "code", f), doraise=True)
        except Exception as e:
            bad_compile.append((f, str(e)))
check(not bad_compile, f"all python compile: bad={bad_compile}")

if os.path.exists(MANIFEST):
    rows = list(csv.DictReader(open(MANIFEST, encoding="utf-8")))
    check(len(rows) > 100, f"manifest entries = {len(rows)}")
    bad = []
    for r in rows:
        p = os.path.join(ROOT, r["relative_path"].replace("/", os.sep))
        if not os.path.exists(p) or os.path.getsize(p) != int(r["bytes"]) or hashlib.sha256(open(p, "rb").read()).hexdigest() != r["sha256"]:
            bad.append(r["relative_path"])
    check(not bad, f"manifest hashes match ({len(bad)} bad)")

if os.path.exists(ZIP):
    z = zipfile.ZipFile(ZIP)
    check(z.testzip() is None, "zip integrity")
    zl = z.namelist()
    for req in ["Cervical_Cancer_Macropinocytosis_Biomolecules_v44_strict.docx", "Cervical_Cancer_Macropinocytosis_Biomolecules_v44_中文阅读版.docx",
                "Supplementary_Tables_v44.xlsx", "Review_Report_v43_to_v44.docx", "README_v44.md", "CODE_MANIFEST_v44.csv",
                "source_tables/v43_epithelial_window_sensitivity.csv", "source_tables/v44_gse44001_adjustment_sensitivity.csv", "source_tables/v44_tcga_zero_time_audit.csv", "source_tables/v44_tcga_10genes_top_negative_mirna.csv", "figures_main/Fig6_epithelial_sensitivity.png"]:
        check(any(x == req or x.endswith("/" + req) for x in zl), f"zip contains {req}")
    check(not any("__pycache__" in x for x in zl), "zip has no __pycache__")
    check(not any(x.endswith(".pyc") for x in zl), "zip has no .pyc")

print("\nRESULT:", "ALL PASS" if not fails else f"{len(fails)} FAIL")
if fails:
    print("FAILED:", fails)
    sys.exit(1)