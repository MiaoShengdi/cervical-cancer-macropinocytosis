# -*- coding: utf-8 -*-
"""Final verification for the v49 submission package."""
import os, re, hashlib, zipfile, py_compile, sys, csv
from docx import Document
from openpyxl import load_workbook
import pandas as pd
import numpy as np

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v49_high_density"
MAIN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v49_strict.docx")
CN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v49_中文阅读版.docx")
XLSX = os.path.join(ROOT, "Supplementary_Tables_v49.xlsx")
README = os.path.join(ROOT, "README_v49.md")
REPORT = os.path.join(ROOT, "Review_Report_v48_to_v49.docx")
MANIFEST = os.path.join(ROOT, "CODE_MANIFEST_v49.csv")
ZIP = os.path.join(ROOT, "v49_high_density_package.zip")
FAILS = []


def check(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        FAILS.append(msg)


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


for p, lab in [(MAIN, "main docx"), (CN, "Chinese reading docx"), (XLSX, "supplementary workbook"), (REPORT, "review report")]:
    check(os.path.exists(p), f"{lab} exists")
doc = Document(MAIN)
ps = [p.text.strip() for p in doc.paragraphs if p.text.strip()]
full = "\n".join(ps)
full_all = full + "\n" + "\n".join(c.text for t in doc.tables for r in t.rows for c in r.cells)
check(ps[1].startswith("An evidence-grading audit of macropinocytosis-related candidates in cervical cancer"), "title present")
check("Simple Summary" not in full and "Received:" not in full, "no Simple Summary or Received placeholder")
abs_txt = next(x for x in ps if x.startswith("Abstract:")).replace("Abstract:", "").strip()
aw = len(abs_txt.split())
check(aw == 200, f"abstract length {aw} == 200")
check("No candidate met criteria (i)–(iii) together" in abs_txt or "No candidate met criteria (i)-(iii) together" in abs_txt, "abstract 0/9 wording present")
check("only PARD6B met the complete-case adjusted DFS criterion" in abs_txt, "abstract complete-case PARD6B wording")
check("single-section spatial estimates are descriptive and are not criterion inputs" in full_all.lower(), "spatial estimates declared descriptive/non-criterion")
check("0/9 met (i)–(iii) together" in full_all, "overall 0/9 wording present")

# v47 banned stale wording / wrong labels
for bad in ["z = 7.72", "random 96-gene sets", "96-gene sets", "random96", "90 tests", "90-test", "10-gene × 9-compartment",
            "primary model includes 14", "all censored without a DFS event are retained only in the primary model",
            "retained only in the primary model as a sensitivity issue", "primary adjusted model was the n = 300",
            "epithelial-adjusted descriptive estimand", "epithelial-adjusted descriptive",
            "unweighted malignant-minus-normal differences for all 55,099", "unweighted malignant-minus-normal difference of +0.560",
            "q values were computed across the 110-gene set", "BH across the 110-gene set",
            "Tables S42 and S43", "mapping each figure panel", "borderline in both models"]:
    check(bad not in full_all, f"v47 banned old wording absent: {bad}")

# v47 key revised wording
for good in [
    "only PARD6B met the complete-case adjusted DFS criterion",
    "unweighted standardized MPscore difference of +0.560",
    "each gene’s mean difference divided by its all-spot SD",
    "Distribution of unweighted standardized malignant-minus-normal differences",
    "epithelial-stratified restricted-support descriptive estimand",
    "depth-overlap-weighted difference +0.721 (unweighted +0.770)",
    "across the 95 evaluable genes of the 110-gene set",
    "81 tests (nine screen-positive genes × nine compartments) and 9 tests (ACTR2 × nine compartments)",
    "GSE44001 complete-case adjusted HR 1.550 (P = 0.00097; n = 286)",
    "Spot-level WLS/OLS P values are descriptive spatial model summaries and were not criterion inputs",
    "univariable (n = 300) and primary adjusted per-SD models (complete case, diameter > 0, n = 286)",
    "GSE44001 complete-case adjusted DFS (tumour diameter + stage; n = 286) P < 0.05",
    "primary complete-case adjusted (n = 286)",
    "14 patients with recorded diameter 0",
    "in GSE44001, only PARD6B met the complete-case adjusted DFS criterion",
    "13,805", "0.194", "0.183", "0.37", "0.42", "0.078", "1.44",
    "not superior to expression-matched random 99-gene sets", "L2-regularized logistic model (C = 1.0)",
    "drawn without replacement from 13,805", "seed 20261225",
    "restricted deciles 2–8, the depth-adjusted decile-fixed-effect OLS estimate was +0.339",
    "across all spots, the corresponding decile-fixed-effect OLS estimate was +0.262",
    "depth-overlap WLS model with linear epithelial adjustment was −0.188 (SE 0.031)",
    "SLC38A7 was borderline in Model A (1.415, 1.000–2.003, P = 0.0501) and nominally below 0.05 in Model B",
    "227 with follow-up; 10 zero-time censored records excluded, leaving 217 informative",
    "43 with follow-up; 2 zero-time censored records excluded, leaving 41 informative",
    "listing packaged files with byte sizes and SHA-256 checksums", "Table S34", "Table S43", "Table S49",
]:
    check(good in full or good in full_all, f"v47 revised wording present: {good}")
check("Table S34" in full and "Table S34" in full_all, "S34 cited in main text and table/caption")
check("16 diameter-0" not in full_all and "14 diameter-0" not in full_all.replace("14 diameter-0", "14 diameter-0"), "diameter-0 wording checked")

for bad in ["non-identifiable", "positivity", "permutation floor", "highest in macrophages", "prespecified families",
            "corrected per-feature", "S1–S50", "withdrawn", "During revision", "has been corrected", "was corrected",
            r"\bv45\b", r"\bv46\b"]:
    if bad.startswith("\\"):
        check(re.search(bad, full) is None, f"no internal/revision wording: {bad}")
    else:
        check(bad not in full_all, f"banned wording absent: {bad}")
for good in ["extrapolation-dependent", "overlap is sparse in the extreme deciles", "empirical matched-control floor",
             "central 95% matched-control range", "Because overlap was sparse in extreme deciles",
             "epithelial decile overlap diagnostics", "restricted per-feature unweighted decile mean"]:
    check(good in full or good in full_all, f"retained wording present: {good}")
check("ACTR2 was similar across mast cells (mean 0.520), macrophages (0.519; range 0.473–0.594), smooth muscle (0.516) and T cells (0.516)" in full, "ACTR2 similar across cell types, not highest")
check("empirical matched-control floor of raw two-sided P = 0.039" in full and "2/(50+1)" in full, "matched-control empirical floor disclosed")
check("all five nominal tests attained this empirical floor" in full and "q = 0.212" in full, "five nominal tests and min q stated")
for good in ["seed 20261225", "seed 20261224", "defined analytical families", "908 eligible miRNAs",
             "matched on mean-expression decile", "detected in >5% of spots", "50 expression- and detection-matched control genes"]:
    check(good in full, f"Methods reproducibility detail: {good}")
for good in ["217 CSCC (54 OS events) and 41 ADC (10 OS events)", "Tables S1, S31, S49, S50 and S51",
             "complete-case models adjusted for age and stage (n = 205; 53 events)", "HR 1.761",
             "1.613 (1.179–2.206, P = 0.0028)", "SLC38A7 was borderline", "ACTR2 was nominally associated",
             "all testable criteria (negative worked example)", "weakly positive for GSK3B"]:
    check(good in full or good in full_all, f"retained result wording: {good}")
check("Table S51" in full and "S1–S51" in full and "Tables S42–S51" in full and "S51 (TCGA-CSCC overall-survival" in full, "S51 cited in text and supplementary list")
check("14 diameter-0" not in full and "14 patients with recorded diameter 0" in full, "diameter-0 described as 14 patients")

# Tables and figures
check(len(doc.tables) == 3, f"tables = {len(doc.tables)}")
check(len(doc.inline_shapes) == 7, f"inline figures = {len(doc.inline_shapes)}")
t1, t2 = doc.tables[0], doc.tables[1]
t1txt = "\n".join(c.text for r in t1.rows for c in r.cells)
t2txt = "\n".join(c.text for r in t2.rows for c in r.cells)
check(len(t1.rows) == 11 and len(t1.columns) == 4, f"Table 1 shape {len(t1.rows)}x{len(t1.columns)}")
check(len(t2.rows) == 6 and len(t2.columns) == 5, f"Table 2 shape {len(t2.rows)}x{len(t2.columns)}")
check("290 for copy-number" in t1txt and "302 for promoter methylation" in t1txt and "303 primary tumours for expression and TME" in t1txt, "Table 1 sample sizes by assay")
check("primary complete-case adjustment (diameter > 0) n = 286" in t1txt and "retained only in a sensitivity model (n = 300)" in t1txt, "Table 1 GSE44001 primary/sensitivity")
for gene in ["GSK3B", "ARPC1B", "PIK3CA", "ITGB1", "SLC38A7", "ARPC5", "PARD6B", "CTNNB1", "DHODH", "ACTR2"]:
    check(gene in t2txt, f"Table 2 contains {gene}")
check("0/9 met (i)–(iii) together" in t2txt, "Table 2 overall 0/9")
check("fails all testable criteria (negative worked example)" in t2txt, "Table 2 ACTR2 all testable criteria")
check("GSE44001 complete-case adjusted HR 1.550 (P = 0.00097; n = 286)" in t2txt, "Table 2 PARD6B n=286")
check("independent GSE44001 complete-case adjusted DFS (tumour diameter + stage; n = 286) P < 0.05" in full, "Table 2 criterion iii n=286")
check("BH values computed across the 95 evaluable genes of the 110-gene family" in full, "Table 2 q 95 evaluable")
check("Spot-level WLS/OLS P values are descriptive spatial model summaries and were not criterion inputs" in full, "Table 2 spot P descriptive note")

# References and DOI
DOI = "https://doi.org/10.5281/zenodo.25665980"
check(DOI in full, "main text contains Zenodo concept DOI")
check(full.count("10.5281/zenodo.25665980") >= 3, f"main text Zenodo DOI occurrences = {full.count('10.5281/zenodo.25665980')}")
check("https://github.com/MiaoShengdi/cervical-cancer-macropinocytosis" in full, "main text contains GitHub URL")
check("archived in Zenodo" in full, "Code/Data Availability describe Zenodo archive")
ri = ps.index("References")
refs = [x for x in ps[ri + 1:] if re.match(r"^\d+\.\s", x)]
check(len(refs) == 28, f"references = {len(refs)}")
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
fig4_v46 = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v46_high_density\figures_main\Fig4_protein_external_validation.png"
check(md5(os.path.join(ROOT, "figures_main", "Fig4_protein_external_validation.png")) != md5(fig4_v46), "Figure 4 differs from v46 (rebuilt)")
v48root = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v48_high_density\figures_main"
for fn in ["Fig2_TCGA_multiomics_survival.png", "Fig3_public_single_cell.png", "Fig4_protein_external_validation.png", "Fig5_spatial_transcriptomics.png", "Fig6_epithelial_sensitivity.png", "Fig7_independent_spatial_validation.png"]:
    check(md5(os.path.join(ROOT, "figures_main", fn)) == md5(os.path.join(v48root, fn)), f"v49 leaves {fn} unchanged from v48")
fn = "Fig1_study_design_bulk.png"
check(md5(os.path.join(ROOT, "figures_main", fn)) != md5(os.path.join(v48root, fn)), "v49 restyles Figure 1 (differs from v48)")
for fn in ["Fig1_study_design_bulk.png", "Fig5_spatial_transcriptomics.png", "Fig6_epithelial_sensitivity.png"]:
    check(os.path.exists(os.path.join(ROOT, "figures_main", fn.replace(".png", ".pdf"))), f"v49 {fn.replace('.png','.pdf')} exists")
f1src = open(os.path.join(ROOT, "code", "build_fig1_v49.py"), encoding="utf-8").read()
check("W, H = 7.2, 8.75" in f1src and "equal_w = 0.3300" in f1src and "E_LEFT, E_RIGHT = 0.055, 0.975" in f1src and "w, h, y0 = 2.06, 1.36, 0.30" in f1src, "Fig1 v49 layout code present (canvas, equal C/D, full-width E, widened A)")
f5src = open(os.path.join(ROOT, "code", "build_fig5_v49.py"), encoding="utf-8").read()
f6src = open(os.path.join(ROOT, "code", "build_fig6_v49.py"), encoding="utf-8").read()
check("76–79% at floor" in f5src and "Linear epithelial-adjusted WLS" in f5src and "#2F6B8A" in f5src and "#C45A3C" in f5src, "Fig5 v48 style/floor/terminology code present")
check("WLS + linear epithelial adj. (all spots)" in f6src and "#2F6B8A" in f6src and "#C45A3C" in f6src and "alpha=0.30" in f6src, "Fig6 v48 style/terminology code present")

# Chinese reading version
cn = Document(CN)
cnps = [p.text.strip() for p in cn.paragraphs if p.text.strip()]
cntext = "\n".join(cnps)
cntext_all = cntext + "\n" + "\n".join(c.text for t in cn.tables for r in t.rows for c in r.cells)
for pat in ["本次修稿", "撤下", "早期版本", "上一版本", "修稿期间", "更正后的", "四阶段", "译自 v46", "与 v46 一致", "译自 v45", "与 v45 一致", "译自 v48", "与 v48 一致", "译自 v47", "与 v47 一致", "positivity", "不可识别", "置换检验下限", "巨噬细胞最高", "227/43", "随机 96", "96 基因集合", "7.72", "−1.054", "两个模型中均处于临界", "将每个图面板", "S42 和 S43", "90 项检验", "90 基因", "全切片上皮校正", "主要上皮校正", "上皮校正描述", "带上皮校正"]:
    check(pat not in cntext_all, f"Chinese reading version clean: {pat}")
check("译自 v49" in cntext and "与 v49 一致" in cntext, "Chinese reading version version note v49")
check(re.search(r"(?<!线性)上皮校正", cntext_all) is None, "Chinese has no unqualified epithelial adjustment wording")
check("290 例用于拷贝数" in cntext_all and "302 例用于启动子甲基化" in cntext_all, "Chinese Table 1 sample sizes")
for need in ["13,805", "+0.194", "0.37", "0.078", "1.44", "0.42", "L2 正则化", "C = 1.0", "受限十分位 2–8 内",
             "+0.262", "−0.188", "SHA-256", "表 S34", "表 S43", "模型 B 中名义低于 0.05",
             "2.1 × 10⁻¹¹", "6.9 × 10⁻⁷", "−0.0002", "217 例 CSCC", "41 例 ADC", "表 S49", "表 S50", "表 S51",
             "所有可检验标准均失败（反面示例）", "经验匹配对照下限", "种子 20261224", "908 个可检验 miRNA", "217 例可评估",
             "完整病例校正 DFS", "主完整病例校正模型（直径 > 0）n = 286", "14 例记录直径为 0 的患者",
             "PARD6B 在纳入直径 0 的敏感性模型（n = 300；HR 1.552，P = 0.00098）",
             "未加权标准化 MPscore 差异 +0.560", "各基因均值差除以其全部 spot 标准差",
             "上皮分层受限支撑描述性估计量", "深度重叠加权差异 +0.721（未加权 +0.770）",
             "81 项检验，以及 ACTR2 × 九个区室共 9 项检验", "95 个可评估基因中计算的 BH", "spot 水平 WLS/OLS P 值仅作描述性空间模型汇总"]:
    check(need in cntext_all, f"Chinese reading version contains: {need}")
check("2/(50+1) = 0.0392" in cntext, "Chinese matched-control P floor")
check("n_m,d × n_n,d/(n_m,d + n_n,d)" in cntext, "Chinese harmonic weight formula")
check("没有候选基因同时达到标准（i）–（iii）" in cntext, "Chinese abstract 0/9 wording")
check("限定于十分位 2–7（排除第 8 十分位）时，PARD6B 为 +0.105" in cntext and "MPscore 为 +0.177（0.100–0.256）" in cntext, "Chinese deciles 2-7 sensitivity")
check("10.5281/zenodo.25665980" in cntext, "Chinese contains Zenodo DOI")
check(len(cn.tables) == 3 and len(cn.inline_shapes) == 7, "Chinese tables/figures")
cnrefs = [x for x in cnps[cnps.index("参考文献") + 1:] if re.match(r"^\d+\.\s", x)] if "参考文献" in cnps else []
check(len(cnrefs) == 28, f"Chinese references = {len(cnrefs)}")

# Workbook
wb = load_workbook(XLSX, read_only=True, data_only=True)
names = wb.sheetnames
check(len(names) == 47 and names[0] == "README", f"workbook sheets = {len(names)}")
check(all(len(s) <= 31 for s in names), "all sheet names <= 31 chars")
for good in ["S1_Survival", "S2_Weighting_Scheme_Ranges", "S6_Restricted_Epithelial", "S16_MatchedControl_27Tests", "S31_NineGene_Audit",
             "S32_NineGene_Spatial", "S34_MPscore_Distribution_Stats", "S36_Restricted_Deciles", "S37_GSE44001_NineGene_DFS",
             "S42_NineGene_Bulk_Platform_LOO", "S43_NineGene_ADC", "S44_NineGene_SingleCell_Summary",
             "S47_NineGene_Restricted_Spatial", "S48_NineGene_Window_Sensitivity", "S49_GSE44001_Adj_Sensitivity",
             "S50_TCGA_ZeroTime_Censoring", "S51_TCGA_Adjusted_OS"]:
    check(good in names, f"sheet exists {good}")
readme_txt = "\n".join(str(v) for row in wb["README"].iter_rows(values_only=True) for v in row if v is not None)
for pat in ["v41", "v42", "v43", "v44", "v45", "v46", "release", "Stale", "Important changes", "replaced", "96-gene", "random96"]:
    check(pat.lower() not in readme_txt.lower(), f"README sheet clean: {pat}")
for need in ["10.5281/zenodo.25665980", "https://github.com/MiaoShengdi/cervical-cancer-macropinocytosis",
             "repository authors Jinxin Wu, Shengdi Miao, Yang Liu", "S48", "S49", "S50", "51", "S6", "2/(50+1)",
             "217 CSCC", "41 ADC", "pairwise-complete miRNA", "empirical matched-control P value",
             "epithelial decile overlap diagnostics", "13,805", "0.365", "0.078", "random 99-gene",
             "primary complete-case diameter + stage (n = 286", "diameter-0-inclusive sensitivity (n = 300)",
             "95 evaluable genes", "81 tests", "9 tests", "0.720553", "0.770397"]:
    check(need in readme_txt, f"README sheet contains: {need}")

# S1 primary/sensitivity
s1 = pd.read_excel(XLSX, sheet_name="S1_Survival")
check(len(s1) == 67, f"S1 rows = {len(s1)}")
check(set(s1[s1["cohort"] == "TCGA-CSCC"]["n"].astype(int)) <= {205, 184, 217}, "S1 TCGA n values 217/205/184")
check(set(s1[s1["cohort"] == "TCGA-ADC"]["n"].astype(int)) == {41}, "S1 ADC n = 41")
sb = s1[s1["analysis_set"].astype(str).str.startswith("B.")]
sc = s1[s1["analysis_set"].astype(str).str.startswith("C.")]
check(len(sb) == 10 and set(sb["n"].astype(int)) == {300} and set(sb["events"].astype(int)) == {38}, "S1 model B 10 rows n=300 events=38")
check(len(sc) == 10 and set(sc["n"].astype(int)) == {286} and set(sc["events"].astype(int)) == {38}, "S1 model C 10 rows n=286 events=38")
sc_g = sc.set_index("gene")
check(abs(float(sc_g.loc["PARD6B", "HR"]) - 1.549790) < 1e-5 and abs(float(sc_g.loc["PARD6B", "P"]) - 0.0009676) < 1e-6, "S1 C PARD6B HR/P exact")
check(abs(float(sc_g.loc["ARPC1B", "HR"]) - 1.306120) < 1e-5 and abs(float(sc_g.loc["ARPC1B", "P"]) - 0.167345) < 1e-6, "S1 C ARPC1B HR/P exact")
size = [int(sc_g.loc[g, "n"]) for g in sc_g.index]
check(set(size) == {286}, "S1 model C n=286 all genes")
ea = s1[s1["analysis_set"].astype(str).str.startswith("E.")]
eb = s1[s1["analysis_set"].astype(str).str.startswith("F.")]
check(len(ea) == 10 and len(eb) == 10 and set(ea["n"].astype(int)) == {205} and set(ea["events"].astype(int)) == {53}, "S1 model E 10 rows n=205 events=53")
check(len(eb) == 10 and set(eb["n"].astype(int)) == {184} and set(eb["events"].astype(int)) == {43}, "S1 model F 10 rows n=184 events=43")

# S34 retained
d34 = pd.read_excel(XLSX, sheet_name="S34_MPscore_Distribution_Stats")
check(d34.shape[0] == 3 and d34.shape[1] == 15, f"S34 shape {d34.shape}")
s34 = d34.set_index("metric")
rm = s34.loc["depth_weighted_diff_mp_vs_transcriptome_matched_random99"]
ru = s34.loc["depth_weighted_diff_mp_vs_transcriptome_unmatched_random99"]
check(abs(float(rm["value"]) - 0.2698318) < 1e-5 and abs(float(rm["random_set_mean"]) - 0.1935368) < 1e-5 and abs(float(rm["random_set_sd"]) - 0.183155) < 1e-5, "S34 matched-null values exact")
check(abs(float(rm["random_set_z"]) - 0.41656) < 0.001 and abs(float(rm["random_set_empirical_p"]) - 0.365269) < 0.0001, "S34 matched z/P exact")
check(abs(float(ru["random_set_mean"]) - 0.0218324) < 1e-5 and abs(float(ru["random_set_sd"]) - 0.172429) < 1e-5 and abs(float(ru["random_set_z"]) - 1.43827) < 0.001 and abs(float(ru["random_set_empirical_p"]) - 0.077844) < 0.0001, "S34 unmatched values exact")
check(set(rm[["random_set_size", "n_pool"]].astype(int)) == {99, 13805} and set(ru[["random_set_size", "n_pool"]].astype(int)) == {99, 13805}, "S34 random set size 99 and pool 13805")
check(int(rm["null_sets"]) == 500 and int(ru["null_sets"]) == 500, "S34 500 null sets each")
d16 = pd.read_excel(XLSX, sheet_name="S16_MatchedControl_27Tests")
check(len(d16) == 27 and int((d16["empirical_p_two_sided"] < 0.05).sum()) == 5, "S16 27 rows, five raw P<0.05")

# S31 updated audit
d31 = pd.read_excel(XLSX, sheet_name="S31_NineGene_Audit")
check(len(d31) == 10 and "top_negative_mirna_name" in d31.columns and "top_negative_mirna_n" in d31.columns and "gse44001_adj_model" in d31.columns, "S31 has miRNA name/n and adj model columns")
d31i = d31.set_index("gene")
check(abs(float(d31i.loc["PARD6B", "gse44001_DFS_HR_adj"]) - 1.549790) < 1e-5 and abs(float(d31i.loc["PARD6B", "gse44001_DFS_P_adj"]) - 0.0009676) < 1e-6, "S31 PARD6B complete-case values")
check(abs(float(d31i.loc["ARPC1B", "gse44001_DFS_HR_adj"]) - 1.306120) < 1e-5 and abs(float(d31i.loc["ARPC1B", "gse44001_DFS_P_adj"]) - 0.167345) < 1e-6, "S31 ARPC1B complete-case values")
check(abs(float(d31i.loc["ACTR2", "gse44001_DFS_HR_adj"]) - 0.932695) < 1e-5 and abs(float(d31i.loc["ACTR2", "gse44001_DFS_P_adj"]) - 0.691099) < 1e-6, "S31 ACTR2 complete-case values")
check("complete-case diameter>0 n=286" in str(d31i.loc["PARD6B", "gse44001_adj_model"]), "S31 adj model label")
check(str(d31i.loc["ITGB1", "top_negative_mirna_name"]) == "hsa-miR-378a-5p" and int(d31i.loc["ITGB1", "top_negative_mirna_n"]) == 301, "S31 ITGB1 miRNA annotation")
check(str(d31i.loc["ARPC1B", "top_negative_mirna_name"]) == "hsa-miR-23b-3p" and int(d31i.loc["ARPC1B", "top_negative_mirna_n"]) == 301, "S31 ARPC1B miRNA annotation")
check(str(d31i.loc["ACTR2", "top_negative_mirna_name"]) == "hsa-miR-20b-3p" and int(d31i.loc["ACTR2", "top_negative_mirna_n"]) == 287, "S31 ACTR2 miRNA annotation")
check(int((d31["overall"].astype(str).str.contains("Not validated")).sum()) == 9 and "Negative worked example" in str(d31i.loc["ACTR2", "overall"]), "S31 overall verdicts")
check("fails all testable criteria" in str(d31i.loc["ACTR2", "overall"]).lower() or "fails all testable criteria" in str(d31i.loc["ACTR2", "verdict"]).lower(), "S31 ACTR2 all testable criteria")
check(str(d31i.loc["PARD6B", "criterion_iii"]) == "Pass" and str(d31i.loc["ARPC1B", "criterion_iii"]).startswith("Fail") and str(d31i.loc["ACTR2", "criterion_iii"]).startswith("Fail"), "S31 criterion iii Pass/Fail rows")
check("complete-case" in str(d31i.loc["ACTR2", "criterion_iii"]) and "diameter>0" in str(d31i.loc["PARD6B", "gse44001_adj_model"]), "S31 criterion iii complete-case labeling")

# S37 updated
d37 = pd.read_excel(XLSX, sheet_name="S37_GSE44001_NineGene_DFS")
check(d37.shape == (10, 12) and set(d37["n"].astype(int)) == {286} and set(d37["events"].astype(int)) == {38}, "S37 shape 10x12 n=286 events=38")
d37i = d37.set_index("gene")
check(abs(float(d37i.loc["PARD6B", "HR_adj"]) - 1.549790) < 1e-5 and abs(float(d37i.loc["PARD6B", "P_adj"]) - 0.0009676) < 1e-6, "S37 PARD6B adj exact")
check(abs(float(d37i.loc["ITGB1", "HR_uni"]) - 1.013954) < 1e-5, "S37 ITGB1 uni 1.013954")
check(abs(float(d37i.loc["ACTR2", "P_adj"]) - 0.691099) < 1e-6, "S37 ACTR2 adj P exact")

# S49 updated
d49 = pd.read_excel(XLSX, sheet_name="S49_GSE44001_Adj_Sensitivity")
check(d49.shape == (30, 10), f"S49 shape {d49.shape}")
check(set(d49["model"]) == {"primary_complete_case", "sensitivity_diameter0_included", "stage_only_sensitivity"}, "S49 model names v47")
check(set(d49.groupby("model")["n"].apply(lambda s: tuple(sorted(set(s.astype(int)))))) == {(286,), (300,)}, "S49 n values primary 286 / sensitivity 300")
p49 = d49[(d49["model"] == "primary_complete_case") & (d49["gene"] == "PARD6B")].iloc[0]
check(abs(float(p49["HR"]) - 1.549790) < 1e-5 and abs(float(p49["P"]) - 0.0009676) < 1e-6, "S49 primary PARD6B exact")
s49 = d49[(d49["model"] == "sensitivity_diameter0_included") & (d49["gene"] == "PARD6B")].iloc[0]
check(abs(float(s49["HR"]) - 1.552116) < 1e-5 and abs(float(s49["P"]) - 0.000981) < 1e-5, "S49 sensitivity PARD6B exact")
a49 = d49[(d49["model"] == "primary_complete_case") & (d49["gene"] == "ARPC1B")].iloc[0]
check(abs(float(a49["HR"]) - 1.306120) < 1e-5 and abs(float(a49["P"]) - 0.167345) < 1e-6, "S49 primary ARPC1B exact")

# S36, S51 retained
d36 = pd.read_excel(XLSX, sheet_name="S36_Restricted_Deciles")
check(d36.shape == (10, 5) and d36["n_malignant"].astype(int).sum() == 4914 and d36["n_normal"].astype(int).sum() == 2621, "S36 decile overlap counts sum 4914/2621")
check(list(d36["n_malignant"].astype(int)) == [15, 41, 255, 482, 607, 648, 686, 715, 727, 738], "S36 malignant counts exact")
check(list(d36["n_normal"].astype(int)) == [739, 712, 499, 271, 147, 105, 67, 39, 26, 16], "S36 normal counts exact")
d51 = pd.read_excel(XLSX, sheet_name="S51_TCGA_Adjusted_OS")
check(d51.shape == (10, 13), f"S51 shape {d51.shape}")
check(set(d51["n_age_stage"].astype(int)) == {205} and set(d51["events_age_stage"].astype(int)) == {53}, "S51 model A n=205 events=53")
check(set(d51["n_age_stage_grade"].astype(int)) == {184} and set(d51["events_age_stage_grade"].astype(int)) == {43}, "S51 model B n=184 events=43")
q = d51.set_index("gene")
check(abs(q.loc["ITGB1", "HR_age_stage"] - 1.7612) < 0.001 and abs(q.loc["ITGB1", "P_age_stage"] - 0.0001183) < 1e-5, "S51 ITGB1 model A exact")
check(abs(q.loc["ITGB1", "HR_age_stage_grade"] - 1.6128) < 0.001 and abs(q.loc["ITGB1", "P_age_stage_grade"] - 0.002767) < 1e-4, "S51 ITGB1 model B exact")
check(abs(q.loc["ACTR2", "HR_age_stage"] - 1.3868) < 0.001 and abs(q.loc["ACTR2", "P_age_stage"] - 0.03416) < 1e-4, "S51 ACTR2 model A exact")
check(abs(q.loc["ACTR2", "HR_age_stage_grade"] - 1.4273) < 0.001 and abs(q.loc["ACTR2", "P_age_stage_grade"] - 0.03567) < 1e-4, "S51 ACTR2 model B exact")
for g in ["GSK3B", "ARPC1B", "PIK3CA", "ARPC5", "PARD6B", "CTNNB1", "DHODH"]:
    check(q.loc[g, "P_age_stage"] > 0.10 and q.loc[g, "P_age_stage_grade"] > 0.10, f"S51 {g} adjusted P > 0.10")

# Source tables & new v47 data
stq = os.path.join(ROOT, "source_tables", "v46_mp_distribution_stats.csv")
check(os.path.exists(stq), "source table v46_mp_distribution_stats exists")
check(not os.path.exists(os.path.join(ROOT, "source_tables", "v41_mp_distribution_stats.csv")), "stale v41 random96 stats absent")
w46 = pd.read_csv(os.path.join(ROOT, "source_tables", "v46_spot_weights.csv"))
check(w46.shape == (7535, 2) and list(w46.columns) == ["spot_id", "w"] and w46["w"].between(0, 1).all() and w46["w"].sum() > 0, "v46 spot weights 7535 rows valid")
st34 = pd.read_csv(stq).set_index("metric")
check(len(st34) == 3 and "v46" not in " ".join(st34.index) and "random96" not in " ".join(st34.index), "v46 stats metric names clean")
s34csv = pd.read_csv(os.path.join(ROOT, "source_tables", "v46_transcriptome_random99_summary.csv"))
check(len(s34csv) == 3 and "observed_99_gene_MPscore" in s34csv["null_type"].values, "summary csv 3 rows")
for fn in ["v47_gse44001_adjustment_sensitivity.csv", "v47_gse44001_dfs_9genes.csv", "v47_nine_gene_audit.csv", "v47_epithelial_content_difference.csv"]:
    check(os.path.exists(os.path.join(ROOT, "source_tables", fn)), f"v47 source table exists {fn}")
epi = pd.read_csv(os.path.join(ROOT, "source_tables", "v47_epithelial_content_difference.csv"))
check(abs(float(epi.loc[epi["weighting"] == "none", "difference"].iloc[0]) - 0.770397) < 1e-6 and abs(float(epi.loc[epi["weighting"].str.contains("overlap"), "difference"].iloc[0]) - 0.720553) < 1e-6, "epithelial content differences exact")
scr = pd.read_csv(os.path.join(ROOT, "source_tables", "v39_MP110_CSCC_bulk_screen.csv"))
check(len(scr) == 110 and int(scr["screen_flag"].astype(str).str.contains("not_evaluable").sum()) == 15, "110-gene screen: 95 evaluable of 110")
ev = scr[scr["q110_random"].notna()].copy()
p = ev["P_random"].astype(float).values
order = np.argsort(p)
m = len(p)
q = np.empty(m); q[order] = np.minimum.accumulate((p[order] * m / np.arange(1, m + 1))[::-1])[::-1]
check(m == 95 and np.allclose(q, ev["q110_random"].astype(float).values, rtol=1e-10, atol=1e-12), "q110_random recomputed at m=95")
scc9 = pd.read_csv(os.path.join(ROOT, "source_tables", "v41_tcga_9genes_scc_marker_correlations.csv"))
sccA = pd.read_csv(os.path.join(ROOT, "source_tables", "v41_tcga_actr2_scc_marker_correlations.csv"))
check(len(scc9) == 81 and len(sccA) == 9, "SCC marker families 81 + 9 rows")
allg = pd.read_csv(os.path.join(ROOT, "source_tables", "v41_ind_all_gene_malignant_normal_summary.csv"))
check(abs(allg["standardized_diff"].mean() + 0.01370) < 1e-4 and abs(allg["standardized_diff"].std(ddof=1) - 0.16232) < 1e-4, "all-gene standardized_diff mean/SD match")

for legacy in ["table_target_multiomics_summary.csv", "table_TME_target_cor.csv", "table_multiomics_variance_decomposition.csv", "table_survival_robustness_v8.csv", "tcga_multivariable_cox_summary.csv", "v41_tcga_9genes_top_negative_mirna.csv"]:
    check(not os.path.exists(os.path.join(ROOT, "source_tables", legacy)), f"legacy source table absent {legacy}")

for pth, label in [(README, "README_v49.md"), (REPORT, "review report"), (MANIFEST, "manifest"), (ZIP, "zip")]:
    check(os.path.exists(pth), f"{label} exists")
readme_md = open(README, encoding="utf-8").read()
for need in ["Supplementary_Tables_v49.xlsx", "v49_high_density_package.zip", "47-sheet", "S34", "13,805", "0.194", "0.365", "0.078",
             "not superior to expression-matched random 99-gene sets", "Jinxin Wu, Shengdi Miao, Yang Liu", "10.5281/zenodo.25665980",
             "L2-regularized logistic model", "Review_Report_v48_to_v49.docx", "200-word abstract",
             "primary complete-case diameter + stage (n = 286", "PARD6B complete-case HR 1.549790",
             "Epithelial content", "0.720553", "0.770397", "unweighted standardized difference", "81 tests", "95 evaluable genes"]:
    check(need in readme_md, f"README_v49.md contains: {need}")
check("random 96-gene sets" not in readme_md and "v46_strict" not in readme_md and "Supplementary_Tables_v46" not in readme_md and "Review_Report_v45_to_v46" not in readme_md, "README_v49.md free of old 96-gene and v46 deliverable wording")
rep = Document(REPORT)
reptxt = "\n".join(p.text for p in rep.paragraphs) + "\n" + "\n".join(c.text for t in rep.tables for r in t.rows for c in r.cells)
check("v48 → v49" in reptxt and "build_fig1_v49.py" in reptxt and "面板 C 与 D" in reptxt and "面板 E" in reptxt and "不涉及任何数据、模型、统计量、阈值、结论" in reptxt, "review report contains v49 Figure 1 layout statements")
check(not any(f.startswith("Cervical_Cancer_Macropinocytosis_Biomolecules_v47") or f == "Supplementary_Tables_v47.xlsx" or f == "v47_high_density_package.zip" or f == "README_v47.md" or f == "Review_Report_v46_to_v47.docx" or f == "CODE_MANIFEST_v47.csv" for f in os.listdir(ROOT)), "no v47 deliverables in v49 root")
check(not any(("v48" in f and ("strict" in f or "中文" in f or "Supplementary_Tables" in f or "README" in f or "CODE_MANIFEST" in f or "package" in f or "Review_Report_v47_to_v48" in f)) for f in os.listdir(ROOT)), "no v48 deliverables in v49 root")
check(os.path.exists(os.path.join(ROOT, "requirements_freeze.txt")) and os.path.exists(os.path.join(ROOT, "sessionInfo.txt")), "environment files exist")

bad_compile = []
for f in sorted(os.listdir(os.path.join(ROOT, "code"))):
    if f.endswith(".py"):
        try:
            py_compile.compile(os.path.join(ROOT, "code", f), doraise=True)
        except Exception as e:
            bad_compile.append((f, str(e)))
check(not bad_compile, f"all python compile: bad={bad_compile}")
check(not any(x in os.listdir(os.path.join(ROOT, "code")) for x in ["v47_content.py", "v47_cn_part1.py", "v47_cn_part2.py", "v47_cn_part3.py", "build_manuscript_v47.py", "build_chinese_v47.py", "build_v47_supp.py", "verify_v47.py", "package_v47.py", "build_review_report_v47.py"]), "no superseded v47 draft modules in code")
check(not any(x in os.listdir(os.path.join(ROOT, "code")) for x in ["v48_content.py", "v48_cn_part1.py", "v48_cn_part2.py", "v48_cn_part3.py", "build_manuscript_v48.py", "build_chinese_v48.py", "build_v48_supp.py", "verify_v48.py", "package_v48.py", "build_review_report_v48.py"]), "no superseded v48 draft modules in code")
for fn in ["v49_content.py", "v49_cn_part1.py", "v49_cn_part2.py", "v49_cn_part3.py", "build_manuscript_v49.py", "build_chinese_v49.py", "build_v49_supp.py", "build_review_report_v49.py", "package_v49.py", "verify_v49.py", "build_fig1_v49.py", "build_fig5_v49.py", "build_fig6_v49.py", "build_fig4_v47.py", "make_v47_source_tables.py"]:
    check(os.path.exists(os.path.join(ROOT, "code", fn)), f"v49 code present {fn}")

if os.path.exists(MANIFEST):
    rows = list(csv.DictReader(open(MANIFEST, encoding="utf-8")))
    check(len(rows) > 100, f"manifest entries = {len(rows)}")
    bad = []
    for r in rows:
        pp = os.path.join(ROOT, r["relative_path"].replace("/", os.sep))
        if not os.path.exists(pp) or os.path.getsize(pp) != int(r["bytes"]) or hashlib.sha256(open(pp, "rb").read()).hexdigest() != r["sha256"]:
            bad.append(r["relative_path"])
    check(not bad, f"manifest hashes match ({len(bad)} bad)")
    check(not any(x in r["relative_path"] for r in rows for x in ["v47_high_density", "v47_strict", "v47_中文", "Supplementary_Tables_v47", "README_v47", "v47_high_density_package", "Review_Report_v46_to_v47", "CODE_MANIFEST_v47"]), "manifest has no v47 deliverables")
    check(not any(("v48" in r["relative_path"] and ("strict" in r["relative_path"] or "中文" in r["relative_path"] or "Supplementary_Tables" in r["relative_path"] or "README" in r["relative_path"] or "CODE_MANIFEST" in r["relative_path"] or "package" in r["relative_path"] or "Review_Report_v47_to_v48" in r["relative_path"])) for r in rows), "manifest has no v48 deliverables")

if os.path.exists(ZIP):
    z = zipfile.ZipFile(ZIP)
    check(z.testzip() is None, "zip integrity")
    zl = z.namelist()
    for req in ["Cervical_Cancer_Macropinocytosis_Biomolecules_v49_strict.docx", "Cervical_Cancer_Macropinocytosis_Biomolecules_v49_中文阅读版.docx",
                "Supplementary_Tables_v49.xlsx", "Review_Report_v48_to_v49.docx", "README_v49.md", "CODE_MANIFEST_v49.csv",
                "source_tables/v47_gse44001_adjustment_sensitivity.csv", "source_tables/v47_gse44001_dfs_9genes.csv",
                "source_tables/v47_nine_gene_audit.csv", "source_tables/v47_epithelial_content_difference.csv",
                "source_tables/v46_mp_distribution_stats.csv", "source_tables/v46_transcriptome_random99_summary.csv",
                "source_tables/v46_spot_weights.csv", "code/make_v47_source_tables.py", "code/build_fig4_v47.py",
                "figures_main/Fig1_study_design_bulk.png", "figures_main/Fig4_protein_external_validation.png", "figures_main/Fig6_epithelial_sensitivity.png", "code/build_fig1_v49.py"]:
        check(any(x == req or x.endswith("/" + req) for x in zl), f"zip contains {req}")
    check(not any("__pycache__" in x for x in zl), "zip has no __pycache__")
    check(not any(x.endswith(".pyc") for x in zl), "zip has no .pyc")
    check(not any("v47_strict" in x or "v47_中文" in x or "Supplementary_Tables_v47" in x or "v47_high_density_package" in x or "Review_Report_v46_to_v47" in x or "README_v47" in x or "CODE_MANIFEST_v47" in x for x in zl), "zip has no v47 deliverables")
    check(not any("v48_strict" in x or "v48_中文" in x or "Supplementary_Tables_v48" in x or "v48_high_density_package" in x or "Review_Report_v47_to_v48" in x or "README_v48" in x or "CODE_MANIFEST_v48" in x for x in zl), "zip has no v48 deliverables")

print("\nRESULT:", "ALL PASS" if not FAILS else f"{len(FAILS)} FAIL")
if FAILS:
    print("FAILED:", FAILS)
    sys.exit(1)