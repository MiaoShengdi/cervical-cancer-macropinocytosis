# -*- coding: utf-8 -*-
"""Verification for v41 deliverables."""
import os, re, hashlib, zipfile, py_compile, sys
from docx import Document
from docx.oxml.ns import qn
from openpyxl import load_workbook
import pandas as pd

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v41_high_density"
MAIN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v41_strict.docx")
XLSX = os.path.join(ROOT, "Supplementary_Tables_v41.xlsx")
fails = []
def check(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond: fails.append(msg)
def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()

check(os.path.exists(MAIN), "main docx exists")
check(os.path.exists(XLSX), "supplementary workbook exists")
doc = Document(MAIN)
ps = [p.text.strip() for p in doc.paragraphs if p.text.strip()]
full = "\n".join(ps)
check(ps[1].startswith("An evidence-grading audit of macropinocytosis-related candidates in cervical cancer"), "title updated")
check("Simple Summary" not in full, "Simple Summary removed")
check("Received:" not in full, "Received placeholder removed")
check("Use of Generative Artificial Intelligence" not in full, "standalone GenAI section removed")
check("Doubao (ByteDance) was used for language editing" in full, "GenAI statement in Methods/Acknowledgments")
abs_txt = next(x for x in ps if x.startswith("Abstract:")).replace("Abstract:", "").strip()
aw = len(abs_txt.split())
check(aw <= 200, f"abstract length {aw} <= 200")
check("S1–S41" in full and "S1–S33" not in full, "supplementary range S1–S41")
for s in ["Table S31", "Table S32", "Table S33", "Table S35", "Table S39", "S40", "S41"]:
    check(s in full, f"main text cites {s}")
check("Table S38" not in full, "no mis-numbered Table S38")
check("not a positive niche" not in full and "no positive fibroblast niche" not in full, "no zero-reference niche verdict")
check("relatively fibroblast/CAF-enriched" in full, "ITGB1 matched-control wording present")
check("GSE39001 GPL201 was strongly positive (+1.137" in full, "ACTR2 per-cohort values present")
check("2.1 × 10⁻¹⁵ to 0.040" in full or "2.1 × 10⁻¹⁵" in full, "ARPC1B LOO corrected range present")
check("five of 27 matched-control comparisons" in full, "all five nominal tests listed")
check("163 probes" in full and "n = 250" in full, "n=250 and 163 probes present")
check("2,000 bootstrap" in full, "bootstrap number present")
check("requirements_freeze.txt" in full and "sessionInfo.txt" in full, "version files cited")
check("no DOI is fabricated" in full or "no DOI fabricated" in full, "no fabricated DOI statement")
check("four grading criteria" in full, "pre-specified criteria sentence present")
ri = ps.index("References")
refs = [x for x in ps[ri + 1:] if re.match(r"^\d+\.\s", x)]
check(len(refs) == 28, f"references = {len(refs)}")
check(len(doc.tables) == 3, f"tables = {len(doc.tables)}")
check(len(doc.inline_shapes) == 7, f"inline figures = {len(doc.inline_shapes)}")
# embedded image MD5 match main figures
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
    check(os.path.exists(os.path.join(ROOT, "figures_supp", f"Supplementary_Figure_S2_nine_gene_audit.{ext}")), f"Suppl Fig S2 {ext} exists")
    check(not os.path.exists(os.path.join(ROOT, "figures_supp", f"Supplementary_Figure_S1.{ext}")), f"Suppl Fig S1 {ext} removed")

wb = load_workbook(XLSX, read_only=True, data_only=True)
names = wb.sheetnames
check(len(names) == 37, f"workbook sheets = {len(names)}")
for bad in ["S8_FourStage_Composition", "S10_Spatial_Controls", "S14_Spatial_Neighbourhood", "S24_FourStage_Matched_Genes", "S27_Reproducibility_Map"]:
    check(bad not in names, f"withdrawn sheet absent {bad}")
for good in ["S2_Weighting_Scheme_Ranges", "S6_Restricted_Epithelial", "S7_Platform_Sensitivity", "S16_MatchedControl_27Tests",
             "S28_Multiplicity_Sensitivity", "S30_Analysis_Set_Accounting", "S31_NineGene_Audit", "S32_NineGene_Spatial",
             "S33_Transcriptome_AllGenes", "S34_MPscore_Distribution_Stats", "S35_SpotType_Depth_Summary", "S36_Restricted_Deciles",
             "S37_GSE44001_NineGene_DFS", "S38_Methylation_Probes", "S39_TCGA_SCC_Markers_n250", "S40_MatchedControl_5Nominal", "S41_Platform_Cohorts"]:
    check(good in names, f"sheet exists {good}")
d16 = pd.read_excel(XLSX, sheet_name="S16_MatchedControl_27Tests")
check(len(d16) == 27, f"S16 rows = {len(d16)}")
check(int((d16["empirical_p_two_sided"] < 0.05).sum()) == 5, "S16 has five raw P<0.05")
d28 = pd.read_excel(XLSX, sheet_name="S28_Multiplicity_Sensitivity")
check(len(d28) == 1 and str(d28.iloc[0]["family"]) == "independent_section_27", "S28 only 27-test family")
d30 = pd.read_excel(XLSX, sheet_name="S30_Analysis_Set_Accounting")
check(len(d30) == 10 and not d30["stage"].astype(str).str.contains("GSE208654").any(), "S30 has 10 rows and no GSE208654 four-stage row")
d31 = pd.read_excel(XLSX, sheet_name="S31_NineGene_Audit")
check(len(d31) == 9 and set(d31["gene"]) == {"GSK3B","ARPC1B","PIK3CA","ITGB1","SLC38A7","ARPC5","PARD6B","CTNNB1","DHODH"}, "S31 has nine genes")
d32 = pd.read_excel(XLSX, sheet_name="S32_NineGene_Spatial")
check(len(d32) == 10 and "ACTR2" in set(d32["gene"]) and len(set(d32["gene"]) - {"ACTR2"}) == 9, f"S32 rows = {len(d32)} (9 + ACTR2)")
d33 = pd.read_excel(XLSX, sheet_name="S33_Transcriptome_AllGenes")
check(len(d33) == 55099, f"S33 rows = {len(d33)}")
d36 = pd.read_excel(XLSX, sheet_name="S36_Restricted_Deciles")
check(len(d36) == 10, f"S36 rows = {len(d36)}")
d40 = pd.read_excel(XLSX, sheet_name="S40_MatchedControl_5Nominal")
check(len(d40) == 5, f"S40 rows = {len(d40)}")

check(os.path.exists(os.path.join(ROOT, "requirements_freeze.txt")), "requirements_freeze exists")
check(os.path.exists(os.path.join(ROOT, "sessionInfo.txt")), "sessionInfo exists")
check(os.path.exists(os.path.join(ROOT, "README_v41.md")), "README_v41 exists")
check(os.path.exists(os.path.join(ROOT, "Review_Report_v40_to_v41.docx")), "review report exists")
check(os.path.exists(os.path.join(ROOT, "CODE_MANIFEST_v41.csv")), "code manifest exists")
check(os.path.exists(os.path.join(ROOT, "v41_high_density_package.zip")), "zip exists")

# compile code
bad_compile = []
for f in sorted(os.listdir(os.path.join(ROOT, "code"))):
    if f.endswith(".py"):
        try: py_compile.compile(os.path.join(ROOT, "code", f), doraise=True)
        except Exception as e: bad_compile.append((f, str(e)))
check(not bad_compile, f"all python compile: bad={bad_compile}")

if os.path.exists(os.path.join(ROOT, "v41_high_density_package.zip")):
    z = zipfile.ZipFile(os.path.join(ROOT, "v41_high_density_package.zip"))
    check(z.testzip() is None, "zip integrity")
    zl = z.namelist()
    for req in ["Cervical_Cancer_Macropinocytosis_Biomolecules_v41_strict.docx", "Supplementary_Tables_v41.xlsx",
                "Review_Report_v40_to_v41.docx", "README_v41.md", "CODE_MANIFEST_v41.csv"]:
        check(any(x.endswith(req) for x in zl), f"zip contains {req}")

print("\nRESULT:", "ALL PASS" if not fails else f"{len(fails)} FAIL")
if fails:
    print("FAILED:", fails)
    sys.exit(1)