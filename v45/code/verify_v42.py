# -*- coding: utf-8 -*-
"""Final verification for the v42 submission package."""
import os, re, hashlib, zipfile, py_compile, sys, csv
from docx import Document
from openpyxl import load_workbook
import pandas as pd

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v42_high_density"
MAIN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v42_strict.docx")
CN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v42_中文阅读版.docx")
XLSX = os.path.join(ROOT, "Supplementary_Tables_v42.xlsx")
README = os.path.join(ROOT, "README_v42.md")
REPORT = os.path.join(ROOT, "Review_Report_v41_to_v42.docx")
MANIFEST = os.path.join(ROOT, "CODE_MANIFEST_v42.csv")
ZIP = os.path.join(ROOT, "v42_high_density_package.zip")
fails = []

def check(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        fails.append(msg)

def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()

def compiled(path):
    return os.path.join(ROOT, path)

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
check(aw <= 250, f"abstract length {aw} <= 250")
check("nine screen-positive genes" in full, "nine-gene audit framing present")
check("seven additional" in full, "seven additional genes framing present")
check("Three proteins (six antibodies); 51 paired proteomes" in full_all, "Table 1 protein row corrected")
check("The analysis follows four reporting rules" in full, "four reporting rules")
check("Failure to meet a criterion denotes insufficient public support" in full and "underpowered rather than protective" in full, "absence-of-evidence limitation present")
check("|rho| ≤ 0.335" in full and "|rho| ≤ 0.307" not in full, "TME correlation upper bound corrected to 0.335")
check("modules A–D contributed smaller positive differences (+0.005 to +0.132)" in full and "−0.274 to −0.016" in full and "−0.274 to −0.017" not in full, "module depth-weighted and WLS ranges separated")
check("95 annotated promoting or inhibiting genes" in full and "Sign-orienting the 99 genes" not in full, "sign-oriented score uses 95 annotated genes")
check("227 of 250 CSCC patients" in full and "43 of 227" not in full and "complete-case" not in full, "TCGA-CSCC survival sample accounting corrected")
check("virtual perturbation" not in full.lower() and "virtual-perturbation" not in full.lower(), "no orphan virtual-perturbation statements")
check("HR 1.486–1.684" in full and "all P ≤ 0.0061" in full, "ITGB1 TME-adjusted survival range reported")
check("Table S1" in full, "main text cites Table S1")
check("minimum q = 0.212" in full and "all q = 0.212" not in full, "BH q wording accurate")
check("PIK3CA restricted OLS positive but harmonic CI included zero" in full_all, "Table 2 PIK3CA row precise")
check("failed (i), including criteria (ii)–(iii)" in full_all, "Table 2 Overall row precise")
check("Table S42" in full and "Table S43" in full and "Tables S44–S46" in full and "Table S47" in full and "Tables S42 and S43" in full, "new supplementary tables cited")
for s in ["S1–S47", "Table S31", "Table S32", "Table S33", "Table S35", "Table S39", "S40", "S41"]:
    check(s in full, f"main text cites {s}")
banned = [r"\bv4[0-2]\b", r"withdrawn", r"four-stage", r"in-house", r"During revision", r"has been corrected", r"was corrected", r"corrected n = 250",
          r"no DOI", r"previously reported", r"earlier version", r"previous n = 259", r"accounting error"]
for pat in banned:
    check(re.search(pat, full, flags=re.I) is None, f"no internal/revision wording: {pat}")
DOI = "https://doi.org/10.5281/zenodo.25665980"
check(DOI in full, "main text contains Zenodo DOI")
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
check("Table 1" in full_all and "GSE39001 (GPL201)" in full_all and "GPL6244 replaces GPL201 (18/5 in place of 29/12)" in full_all, "platform order correct")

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

cn = Document(CN)
cnps = [p.text.strip() for p in cn.paragraphs if p.text.strip()]
cntext = "\n".join(cnps)
for pat in ["本次修稿", "撤下", "早期版本", "上一版本", "修稿期间", "更正后的", "四阶段"]:
    check(pat not in cntext, f"Chinese reading version clean: {pat}")
check("本分析遵循四条报告规则" in cntext and "未达到某项标准表示现有公开证据" in cntext, "Chinese reading version synced")
check("|rho| ≤ 0.335" in cntext and "|rho| ≤ 0.307" not in cntext, "Chinese TME correlation bound corrected")
check("+0.005 至 +0.132" in cntext and "−0.274 至 −0.016" in cntext and "−0.274 至 −0.017" not in cntext, "Chinese module ranges corrected")
check("95 个促进或抑制基因" in cntext and "99 个基因进行方向校正" not in cntext, "Chinese sign-oriented count corrected")
check("250 例 CSCC 患者中的 227 例" in cntext and "43 例" not in cntext, "Chinese survival sample accounting corrected")
check("虚拟扰动" not in cntext, "Chinese version has no orphan virtual perturbation")
check("HR 1.486–1.684" in cntext, "Chinese TME-adjusted survival range reported")
check("重复 aliquot" not in cntext and "n = 259" not in cntext, "Chinese Fig2 caption has no revision residue")
check("10.5281/zenodo.25665980" in cntext, "Chinese reading version contains Zenodo DOI")
check(cntext.count("10.5281/zenodo.25665980") >= 3, "Chinese reading version mentions Zenodo DOI in Methods, Data and Code statements")
check(len(cn.tables) == 3 and len(cn.inline_shapes) == 7, "Chinese reading version tables/figures")
cnrefs = [x for x in cnps[cnps.index("参考文献") + 1:] if re.match(r"^\d+\.\s", x)] if "参考文献" in cnps else []
print("CN refs found:", len(cnrefs), "paras:", len(cnps))

wb = load_workbook(XLSX, read_only=True, data_only=True)
names = wb.sheetnames
check(len(names) == 43 and names[0] == "README", f"workbook sheets = {len(names)}")
for bad in ["S8_FourStage_Composition", "S10_Spatial_Controls", "S14_Spatial_Neighbourhood", "S24_FourStage_Matched_Genes", "S27_Reproducibility_Map"]:
    check(bad not in names, f"withdrawn sheet absent {bad}")
for good in ["S2_Weighting_Scheme_Ranges", "S6_Restricted_Epithelial", "S7_Platform_Sensitivity", "S16_MatchedControl_27Tests",
             "S28_Multiplicity_Sensitivity", "S30_Analysis_Set_Accounting", "S31_NineGene_Audit", "S32_NineGene_Spatial",
             "S33_Transcriptome_AllGenes", "S34_MPscore_Distribution_Stats", "S35_SpotType_Depth_Summary", "S36_Restricted_Deciles",
             "S37_GSE44001_NineGene_DFS", "S38_Methylation_Probes", "S39_TCGA_SCC_Markers_n250", "S40_MatchedControl_5Nominal",
             "S41_Platform_Cohorts", "S42_NineGene_Bulk_Platform_LOO", "S43_NineGene_ADC", "S44_NineGene_SingleCell_Summary",
             "S45_NineGene_GSE168652", "S46_NineGene_GSE171894", "S47_NineGene_Restricted_Spatial"]:
    check(good in names, f"sheet exists {good}")

readme_txt = "\n".join(str(v) for row in wb["README"].iter_rows(values_only=True) for v in row if v is not None)
for pat in ["v41", "v42", "release", "Stale", "Important changes", "replaced"]:
    check(pat.lower() not in readme_txt.lower(), f"README sheet clean: {pat}")
check("10.5281/zenodo.25665980" in readme_txt, "README sheet contains Zenodo DOI")
check("https://github.com/MiaoShengdi/cervical-cancer-macropinocytosis" in readme_txt, "README sheet contains GitHub URL")
check("repository authors Jinxin Wu, Shengdi Miao, Yang Liu" in readme_txt, "README sheet author credit")

d16 = pd.read_excel(XLSX, sheet_name="S16_MatchedControl_27Tests")
check(len(d16) == 27 and int((d16["empirical_p_two_sided"] < 0.05).sum()) == 5, "S16 27 rows, five raw P<0.05")
s1 = pd.read_excel(XLSX, sheet_name="S1_Survival")
check(len(s1) == 47, f"S1 rows = {len(s1)} (20 TCGA + 20 GSE44001 + 7 TME sensitivity)")
check(set(s1["analysis_set"].astype(str).str[0]) == {"A", "B", "C", "D"}, "S1 contains four current analysis blocks")
s1_base = s1[(s1["cohort"] == "TCGA-CSCC") & (s1["gene"] == "ITGB1") & (s1["analysis_set"].astype(str).str.startswith("A."))].iloc[0]
check(abs(float(s1_base["HR"]) - 1.6057) < 0.002 and abs(float(s1_base["P"]) - 0.001006) < 0.0001, "S1 TCGA-CSCC ITGB1 baseline matches Figure 2 (HR 1.606)")
tme_rows = s1[s1["analysis_set"].astype(str).str.startswith("D.")].set_index("adjustment")
check(len(tme_rows) == 7 and abs(tme_rows["HR"].min() - 1.486) < 0.002 and abs(tme_rows["HR"].max() - 1.684) < 0.002 and tme_rows["P"].max() < 0.0062, "S1 TME sensitivity 7 models, HR 1.486-1.684, all P<=0.0061")
check(abs(float(tme_rows.loc["CAF + Macrophage + Cytotoxic", "HR"]) - 1.621) < 0.002, "S1 combined TME model HR 1.621")
gse_itgb1 = s1[(s1["cohort"].astype(str).str.startswith("GSE44001")) & (s1["gene"] == "ITGB1")].set_index("adjustment")
check(abs(float(gse_itgb1.loc["none", "P"]) - 0.9342) < 0.001, "S1 GSE44001 ITGB1 univariable DFS matches current table (P=0.934)")
gse_arpc = s1[(s1["cohort"].astype(str).str.startswith("GSE44001")) & (s1["gene"] == "ARPC1B") & (s1["adjustment"] == "tumour diameter + stage")].iloc[0]
check(abs(float(gse_arpc["P"]) - 0.1556) < 0.001, "S1 GSE44001 ARPC1B adjusted DFS matches current table (P=0.156)")
check(abs(s1["HR"] - 1.7107).min() > 0.01, "S1 has no stale legacy ITGB1 HR 1.7107")
check("Current survival models for the nine screen-positive genes plus ACTR2" in readme_txt, "README sheet S1 description updated")
d31 = pd.read_excel(XLSX, sheet_name="S31_NineGene_Audit")
check(len(d31) == 10, f"S31 rows = {len(d31)}")
check(set(d31["gene"]) == {"GSK3B", "ARPC1B", "PIK3CA", "ITGB1", "SLC38A7", "ARPC5", "PARD6B", "CTNNB1", "DHODH", "ACTR2"}, "S31 gene set")
d31i = d31.set_index("gene")
check(d31i.loc["GSK3B", "criterion_i"] == "Pass" and d31i.loc["GSK3B", "criterion_ii"] == "Pass (nominal)" and d31i.loc["GSK3B", "criterion_iii"] == "Fail", "S31 GSK3B pass i+ii only")
check(d31i.loc["ARPC5", "criterion_i"] == "Pass" and d31i.loc["ARPC5", "criterion_ii"] == "Pass (nominal)" and d31i.loc["ARPC5", "criterion_iii"] == "Fail", "S31 ARPC5 pass i+ii only")
check(d31i.loc["PARD6B", "criterion_i"] == "Fail" and d31i.loc["PARD6B", "criterion_ii"] == "Not testable" and d31i.loc["PARD6B", "criterion_iii"] == "Pass", "S31 PARD6B pass iii only")
check(d31i.loc["PIK3CA", "criterion_i"] == "Pass" and d31i.loc["CTNNB1", "criterion_i"] == "Pass", "S31 PIK3CA/CTNNB1 pass i only")
for g in ["ITGB1", "ARPC1B", "SLC38A7", "DHODH"]:
    check(d31i.loc[g, "criterion_i"] == "Fail", f"S31 {g} fails i")
check(all(str(d31i.loc["ACTR2", c]).startswith("Fail") for c in ["criterion_i", "criterion_ii", "criterion_iii"]), "S31 ACTR2 negative worked example")
check((d31["overall"].astype(str).str.contains("Not validated")).sum() == 9 and "Negative worked example" in str(d31i.loc["ACTR2", "overall"]), "S31 overall verdicts")

for sh, n in [("S42_NineGene_Bulk_Platform_LOO", 10), ("S43_NineGene_ADC", 10), ("S44_NineGene_SingleCell_Summary", 10), ("S47_NineGene_Restricted_Spatial", 10)]:
    d = pd.read_excel(XLSX, sheet_name=sh)
    check(len(d) == n, f"{sh} rows = {len(d)}")
d47 = pd.read_excel(XLSX, sheet_name="S47_NineGene_Restricted_Spatial").set_index("gene")
check(d47.loc["PARD6B", "restricted_decile_harmonic"] > 0 and d47.loc["PARD6B", "restricted_ci_low"] > 0 and d47.loc["PARD6B", "restricted_ols_p"] < 0.05, "S47 PARD6B positive robust")
check(d47.loc["GSK3B", "restricted_ci_low"] < 0 < d47.loc["GSK3B", "restricted_ci_high"], "S47 GSK3B CI includes zero")
s28 = pd.read_excel(XLSX, sheet_name="S28_Multiplicity_Sensitivity")
check(len(s28) == 1, "S28 only 27-test family row")
# no internal words anywhere in workbook
hits = []
for s in wb.sheetnames:
    for row in wb[s].iter_rows(values_only=True):
        for v in row:
            if isinstance(v, str) and re.search(r"\bv4[0-2]\b|withdraw|four-stage|revision|stale", v, flags=re.I):
                hits.append((s, v[:100]))
check(not hits, f"workbook has no internal wording ({len(hits)} hits)")

for p, label in [(README, "README_v42"), (REPORT, "review report"), (MANIFEST, "manifest"), (ZIP, "zip")]:
    check(os.path.exists(p), f"{label} exists")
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

if os.path.exists(ZIP):
    z = zipfile.ZipFile(ZIP)
    check(z.testzip() is None, "zip integrity")
    zl = z.namelist()
    for req in ["Cervical_Cancer_Macropinocytosis_Biomolecules_v42_strict.docx", "Cervical_Cancer_Macropinocytosis_Biomolecules_v42_中文阅读版.docx",
                "Supplementary_Tables_v42.xlsx", "Review_Report_v41_to_v42.docx", "README_v42.md", "CODE_MANIFEST_v42.csv"]:
        check(any(x == req or x.endswith("/" + req) for x in zl), f"zip contains {req}")
    check(not any("__pycache__" in x for x in zl), "zip has no __pycache__")
    check(not any(x.endswith(".pyc") for x in zl), "zip has no .pyc")

print("\nRESULT:", "ALL PASS" if not fails else f"{len(fails)} FAIL")
if fails:
    print("FAILED:", fails)
    sys.exit(1)