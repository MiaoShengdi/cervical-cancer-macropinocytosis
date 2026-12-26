# -*- coding: utf-8 -*-
"""Full verification of v40 submission package."""
import os, re, csv, hashlib, zipfile, sys
from collections import Counter
from docx import Document
from openpyxl import load_workbook

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v40_high_density"
MAIN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v40_strict.docx")
XLSX = os.path.join(ROOT, "Supplementary_Tables_v40.xlsx")
REPORT = os.path.join(ROOT, "Review_Report_v39_to_v40.docx")
README = os.path.join(ROOT, "README_v40.md")
MANIFEST = os.path.join(ROOT, "CODE_MANIFEST_v40.csv")
ZIP = os.path.join(ROOT, "v40_high_density_package.zip")
FIG = os.path.join(ROOT, "figures_main")
SUPP = os.path.join(ROOT, "figures_supp")
ST = os.path.join(ROOT, "source_tables")
CODE = os.path.join(ROOT, "code")

npass = 0; nfail = 0
def check(name, cond, detail=""):
    global npass, nfail
    if cond:
        npass += 1; print("PASS |", name)
    else:
        nfail += 1; print("FAIL |", name, "|", str(detail)[:300])

def md5(path):
    return hashlib.md5(open(path,"rb").read()).hexdigest()
def sha256(path):
    h = hashlib.sha256()
    with open(path,"rb") as f:
        for ch in iter(lambda: f.read(1<<20), b""):
            h.update(ch)
    return h.hexdigest()

# ---- 0. files
expected_root = [
    "Cervical_Cancer_Macropinocytosis_Biomolecules_v40_strict.docx",
    "Supplementary_Tables_v40.xlsx", "Review_Report_v39_to_v40.docx", "README_v40.md",
    "CODE_MANIFEST_v40.csv", "v40_high_density_package.zip",
    "Figure2_source_values.csv", "Table_S3_MP110_gene_set.csv", "Table_S5_MPscore_genes.csv",
    "code", "figures_main", "figures_supp", "source_tables"]
for f in expected_root:
    check("root contains " + f, os.path.exists(os.path.join(ROOT, f)))
for old in ["Cervical_Cancer_Macropinocytosis_Biomolecules_v39_strict.docx","Supplementary_Tables_v39.xlsx","Review_Report_v38_to_v39.docx","README_v39.md","CODE_MANIFEST_v39.csv","v39_high_density_package.zip"]:
    check("no v39 old deliverable in v40 root: " + old, not os.path.exists(os.path.join(ROOT, old)))

# ---- 1. main docx
d = Document(MAIN)
ps = [p.text.strip() for p in d.paragraphs]
full = "\n".join(ps)
check("main paragraphs total = 167", len(ps) == 167, len(ps))
check("main paragraphs non-empty = 159", sum(1 for x in ps if x) == 159, sum(1 for x in ps if x))
check("main tables = 3", len(d.tables) == 3, len(d.tables))
dims = [(len(t.rows), len(t.columns)) for t in d.tables]
check("table dims 11x4, 10x4, 43x2", dims == [(11,4),(10,4),(43,2)], dims)
check("inline shapes = 8", len(d.inline_shapes) == 8, len(d.inline_shapes))

ai = [i for i,x in enumerate(ps) if x.startswith("Abstract:")][0]
abs_words = len(ps[ai].replace("Abstract:","").strip().split())
check("Abstract <= 250 words", abs_words <= 250, abs_words)
print("INFO | Abstract words =", abs_words)
si = [i for i,x in enumerate(ps) if x.startswith("Simple Summary:")][0]
ss_words = len(ps[si].replace("Simple Summary:","").strip().split())
check("Simple Summary <= 250 words", ss_words <= 250, ss_words)
print("INFO | Simple Summary words =", ss_words)
ri = [i for i,x in enumerate(ps) if x == "References"][0]
refs = [x for x in ps[ri+1:] if re.match(r"^\d+\.\s", x)]
nums = [int(re.match(r"^(\d+)\.", x).group(1)) for x in refs]
check("49 numbered references", len(refs) == 49, len(refs))
check("references numbered 1..49", nums == list(range(1,50)), nums[:5])

# banned strings
banned = ["v39","v38","v37","Figure 5A,B","Figure 5D,E","Figure 5E","subset of nine","No Supplementary Figures",
          "nominally below","nominal only","nominal two-sided","triangles indicate","triangles mark","asterisks denote",
          "NS / Nominal","deleted from this version","were removed from this version","9 screen-positive genes",
          "fixed 1,170-gene analysis set","did not contribute expression values","1,048 retained markers",
          "single-cell context and marker-module analyses","transferable evidence-grading workflow","five explicit rules",
          "S1–S28","Table S7. Epithelial","Table S8. Bulk"]
for b in banned:
    check("banned absent: " + b, b not in full)

# required strings
required = ["Table S25","Table S26","Table S27","Table S28","Table S29","Table S30","Supplementary Figure S1",
            "six explicit rules","To test whether the unsigned 99-gene mean concealed opposing effects",
            "sign-oriented score","+0.356","+0.254","+0.077","+0.190","negative rather than zero",
            "relative specificity check","computational reproducibility","post hoc reproducibility audit with an evidence-grading framework",
            "Tables S16 and S18","Independent-section spatial context and marker-module analyses",
            "1,253-gene spot-level export matrix","445-gene external marker count matrix","215 genes in this matrix",
            "nine screen-positive","ACTR2 was null"]
for r in required:
    check("required present: " + r, r in full)
check("only one standalone Table S18 (Supplementary Materials directory)", full.count("Table S18") == 1, full.count("Table S18"))
check("27-test references Tables S16 and S18 >=3", full.count("Tables S16 and S18") >= 3, full.count("Tables S16 and S18"))

# captions and order
idx = {}
for label in ["Figure 1.","Figure 2.","Figure 3.","Figure 4.","Figure 5.","Figure 6.","Figure 7.","Supplementary Figure S1.","2.7. Evidence Synthesis"]:
    hits = [i for i,x in enumerate(ps) if x.startswith(label)]
    check("exactly one caption/heading: " + label, len(hits) == 1, hits)
    idx[label] = hits[0]
check("caption order Fig1<...<Fig7<SuppS1<2.7", all(idx[a] < idx[b] for a,b in zip(
    ["Figure 1.","Figure 2.","Figure 3.","Figure 4.","Figure 5.","Figure 6.","Figure 7.","Supplementary Figure S1."],
    ["Figure 2.","Figure 3.","Figure 4.","Figure 5.","Figure 6.","Figure 7.","Supplementary Figure S1.","2.7. Evidence Synthesis"])))
cap5 = ps[idx["Figure 5."]]
check("Fig5 caption spatial context A=boxplots/B=heatmap/C=matched-control", all(k in cap5 for k in ["spatial context","boxplots","Spearman correlations","matched-control","normal and malignant","Tables S16 and S18"]) and "single-cell" not in cap5 and "Four-stage" not in cap5)
capS1 = ps[idx["Supplementary Figure S1."]]
check("Supp Fig S1 caption describes four-stage contextual only", all(k in capS1 for k in ["Four-stage same-cohort","contextual description only","no candidate or pathway conclusion"]))
p25 = [p for p in ps if p.startswith("2.5. Four-Stage Spatial Mapping")][0]
check("2.5 heading marks same-cohort contextual supplementary", "Supplementary Context" in p25)
check("2.5 text says moved to Supplementary Figure S1", any("moved to Supplementary Figure S1 as contextual description only, not candidate validation" in p for p in ps))
check("abstract mentions sign-oriented score and +0.190", "sign-oriented score was +0.190" in ps[ai])
check("Discussion explains negative null as transcriptome-wide shift", any("reflect a transcriptome-wide shift between malignant and normal spots" in p for p in ps))
check("Limitations says null not zero-centred", any("random-gene null is not zero-centred" in p for p in ps))
check("Methods 5.5 has exact 1170 accounting", any("1,064 external-reference candidate markers, 106 macropinocytosis genes with seven overlapping, and seven additional QC markers" in p for p in ps))
check("Data Availability says request panel contributes expression", any("is a request panel, not a non-contributing universe" in p for p in ps))

# image md5 & order
exp_md5 = ["1a58bbfb5f2f2921d88bcdb75d59df27","70060b7fddbc79a75f29d4e55dabe0a3","db4e8072c7d6daf27e7fb67a4cf8eb19",
           "43ccc7ebaf3494722ad841fc96fd517c","6a007c4f7e8ffc50ebf540a4f5e0b6a0","b6fa9e288a795f44490d3b4c9729e9fb",
           "dd26a9f0caba55f5435764f457585c06","5ccbdfbf2c39c18ad4f468c0ccfb3e10"]
got = []
for shape in d.inline_shapes:
    rid = shape._inline.graphic.graphicData.pic.blipFill.blip.embed
    got.append(hashlib.md5(d.part.related_parts[rid].blob).hexdigest())
check("embedded 8 PNG MD5 match expected order Fig1-7+SuppS1", got == exp_md5, got)
for fn in ["Fig1_study_design_bulk","Fig2_TCGA_multiomics_survival","Fig3_public_single_cell","Fig4_protein_external_validation","Fig5_spatial_transcriptomics","Fig6_epithelial_sensitivity","Fig7_independent_spatial_validation"]:
    check("main figure PNG+PDF exist: " + fn, os.path.exists(os.path.join(FIG, fn+".png")) and os.path.exists(os.path.join(FIG, fn+".pdf")))
check("supp figure PNG+PDF exist", os.path.exists(os.path.join(SUPP, "Supplementary_Figure_S1.png")) and os.path.exists(os.path.join(SUPP, "Supplementary_Figure_S1.pdf")))
for fn, h in zip(["Fig1_study_design_bulk","Fig2_TCGA_multiomics_survival","Fig3_public_single_cell","Fig4_protein_external_validation","Fig5_spatial_transcriptomics","Fig6_epithelial_sensitivity","Fig7_independent_spatial_validation"], exp_md5[:7]):
    check("file MD5 " + fn, md5(os.path.join(FIG, fn+".png")) == h)
check("file MD5 Supplementary_Figure_S1", md5(os.path.join(SUPP, "Supplementary_Figure_S1.png")) == exp_md5[7])

# ---- 2. workbook
wb = load_workbook(XLSX, read_only=True, data_only=True)
sheetnames = wb.sheetnames
check("workbook 31 sheets = README + S1..S30", len(sheetnames) == 31 and sheetnames[0] == "README" and sheetnames[-2:] == ["S29_Module_Signed_MPscore","S30_Analysis_Set_Accounting"], len(sheetnames))
def dims_of(name):
    ws = wb[name]; return (ws.max_row, ws.max_column)
check("S25 dims 10x17", dims_of("S25_NNLS_Simulation_Benchmark") == (10,17), dims_of("S25_NNLS_Simulation_Benchmark"))
check("S26 dims 111x10", dims_of("S26_MP110_CSCC_Bulk_Screen") == (111,10), dims_of("S26_MP110_CSCC_Bulk_Screen"))
check("S27 dims 12x6", dims_of("S27_Reproducibility_Map") == (12,6), dims_of("S27_Reproducibility_Map"))
check("S28 dims 4x9", dims_of("S28_Multiplicity_Sensitivity") == (4,9), dims_of("S28_Multiplicity_Sensitivity"))
check("S29 dims 11x14", dims_of("S29_Module_Signed_MPscore") == (11,14), dims_of("S29_Module_Signed_MPscore"))
check("S30 dims 12x5", dims_of("S30_Analysis_Set_Accounting") == (12,5), dims_of("S30_Analysis_Set_Accounting"))

# S6/S7 titles
ws6 = wb["S6_MPscore_Epithelial"]; ws7 = wb["S7_Meta_Sensitivity"]
check("S6 title Table S6", str(ws6.cell(1,1).value).startswith("Table S6."), ws6.cell(1,1).value)
check("S7 title Table S7", str(ws7.cell(1,1).value).startswith("Table S7."), ws7.cell(1,1).value)

# S29 contents
ws = wb["S29_Module_Signed_MPscore"]
hdr29 = [ws.cell(1,c).value for c in range(1,15)]
def val29(name):
    c = hdr29.index(name)+1
    return {str(ws.cell(r,1).value): ws.cell(r,c).value for r in range(2, ws.max_row+1)}
d29 = val29("depth_weighted_diff"); lo29 = val29("ci_low"); hi29 = val29("ci_high")
wepi = val29("wls_epithelial_beta"); n29 = val29("n_genes"); rho29 = val29("spearman_rho_epithelial")
check("S29 10 score rows", len(d29) == 10, len(d29))
check("S29 reference unsigned 0.2698 CI 0.1974-0.3438", abs(float(d29["MPscore_unsigned_99"])-0.2698)<1e-4 and abs(float(lo29["MPscore_unsigned_99"])-0.1974)<1e-4 and abs(float(hi29["MPscore_unsigned_99"])-0.3438)<1e-4, (d29["MPscore_unsigned_99"],lo29["MPscore_unsigned_99"],hi29["MPscore_unsigned_99"]))
check("S29 module counts sum 99 (A-F)", sum(int(n29[k]) for k in ["module_A","module_B","module_C","module_D","module_E","module_F"]) == 99, [n29[k] for k in ["module_A","module_B","module_C","module_D","module_E","module_F"]])
check("S29 module E +0.3564/F +0.2538", abs(float(d29["module_E"])-0.3564)<1e-4 and abs(float(d29["module_F"])-0.2538)<1e-4)
check("S29 WLS epithelial only F positive", float(wepi["module_F"])>0 and all(float(wepi[k])<0 for k in ["module_A","module_B","module_C","module_D","module_E"]), [wepi[k] for k in ["module_A","module_B","module_C","module_D","module_E","module_F"]])
check("S29 direction scores 84/11/95 and signed +0.1898/-0.2428", int(n29["promotes_only_84"])==84 and int(n29["inhibits_only_11"])==11 and int(n29["signed_95"])==95 and abs(float(d29["signed_95"])-0.1898)<1e-4 and abs(float(wepi["signed_95"])+0.2428)<1e-4)
check("S29 epithelial rho range A 0.0039 to B 0.3633", abs(float(rho29["module_A"])-0.0039)<1e-4 and abs(float(rho29["module_B"])-0.3633)<1e-4)

# S30 contents
ws = wb["S30_Analysis_Set_Accounting"]
hdr30 = [ws.cell(1,c).value for c in range(1,6)]
rows30 = [[ws.cell(r,c).value for c in range(1,6)] for r in range(2, ws.max_row+1)]
ns30 = [int(r[2]) for r in rows30]
check("S30 11 rows and count set", len(rows30)==11 and set(ns30)=={110,1170,1148,1048,660,99,96,105,1253,445,106}, ns30)
check("S30 row2 1170 composition 7 overlap + 7 QC", "1,064" in rows30[1][3] and "7 overlapping" in rows30[1][3] and "7 additional QC" in rows30[1][3], rows30[1][3])
check("S30 row9 1253 = 1148+105", "1,148 + 105 = 1,253" in rows30[8][3], rows30[8][3])
check("S30 row10 445 separate external markers", "445" in rows30[9][3] and "NNLS" in rows30[9][4], rows30[9])
check("S30 row5 660 = 215 + 445", "215" in rows30[4][3] and "445" in rows30[4][3], rows30[4][3])

# README workbook
ws = wb["README"]
readme_rows = {}
for r in range(2, ws.max_row+1):
    readme_rows[str(ws.cell(r,1).value)] = (ws.cell(r,2).value or "", ws.cell(r,3).value or "")
check("workbook README has Table S1..S30", all(("Table S%d" % i) in readme_rows for i in range(1,31)), [("Table S%d" % i) for i in range(1,31) if ("Table S%d" % i) not in readme_rows])
check("workbook README has Table S29/S30", "S29" in readme_rows.get("Table S29",("",""))[1] and "S30" in readme_rows.get("Table S30",("",""))[1])
check("workbook README Version starts v40", str(readme_rows.get("Version",("",""))[0]).startswith("v40"))
check("workbook README notes S6/S7 title correction", "S6 and S7 internal titles were corrected" in str(readme_rows.get("Notes",("",""))[0]))
check("workbook README Analysis code mentions v40 scripts", all(k in str(readme_rows.get("Analysis code",("",""))[0]) for k in ["build_v40_module_signed.py","build_manuscript_v40.py","build_v40_supp.py","verify_v40.py"]))
check("workbook README S10 joint q 0.167", "0.167" in str(readme_rows.get("Table S10",("",""))[0]) and "0.154" not in str(readme_rows.get("Table S10",("",""))[0]))
wb.close()

# ---- 3. source tables and code
st_files = sorted(os.listdir(ST))
check("source_tables 34 CSVs", len(st_files) == 34 and all(f.endswith(".csv") for f in st_files), len(st_files))
for f in ["v40_module_signed_mp_score.csv","v40_analysis_set_accounting.csv","v39_NNLS_simulation_benchmark.csv","v39_MP110_CSCC_bulk_screen.csv"]:
    check("source table exists: " + f, os.path.exists(os.path.join(ST,f)))
code_files = sorted(os.listdir(CODE))
py_files = [f for f in code_files if f.endswith(".py")]
check("code 26 files (25 py + 1 R)", len(code_files) == 26 and len(py_files) == 25 and "19_export_independent_spatial.R" in code_files, (len(code_files), len(py_files)))
bad_compile = []
for f in py_files:
    try:
        compile(open(os.path.join(CODE,f), encoding="utf-8").read(), f, "exec")
    except Exception as e:
        bad_compile.append((f, str(e)))
check("all Python scripts compile", not bad_compile, bad_compile)
for f in ["build_v40_module_signed.py","v40_content.py","build_manuscript_v40.py","build_v40_supp.py","build_review_report_v40.py","verify_v40.py","package_v40.py"]:
    check("v40 script present: " + f, f in code_files)

# manifest
check("CODE_MANIFEST_v40.csv exists", os.path.exists(MANIFEST))
man = {}
with open(MANIFEST, encoding="utf-8-sig", newline="") as fh:
    for row in csv.DictReader(fh):
        man[row["relative_path"]] = (int(row["bytes"]), row["sha256"])
expected_manifest_paths = ["code/" + f for f in code_files] + ["source_tables/" + f for f in st_files]
check("manifest lists all code + source_tables (60 rows)", sorted(man.keys()) == sorted(expected_manifest_paths) and len(man)==60, (len(man), len(expected_manifest_paths)))
mismatch = []
for rel,(sz,h) in man.items():
    p = os.path.join(ROOT, rel.replace("/", os.sep))
    if os.path.getsize(p) != sz or sha256(p) != h:
        mismatch.append(rel)
check("manifest sizes and SHA256 all match", not mismatch, mismatch)

# ---- 4. report, README, zip
check("review report exists and non-empty", os.path.exists(REPORT) and os.path.getsize(REPORT) > 10000)
rd = Document(REPORT); rtxt = "\n".join(p.text for p in rd.paragraphs)
check("report mentions six attack classes, S29, S30, verify_v40", all(k in rtxt for k in ["六类","S29","S30","verify_v40.py","死敌"]))
check("report table closure 7 rows", len(rd.tables) >= 1 and len(rd.tables[0].rows) == 7, len(rd.tables[0].rows) if rd.tables else 0)
check("README_v40.md exists", os.path.exists(README) and os.path.getsize(README) > 5000)
rmd = open(README, encoding="utf-8").read()
check("README contains S25-S30, Supp Fig S1, code manifest, package_v40", all(k in rmd for k in ["Table S25","Table S26","Table S27","Table S28","Table S29","Table S30","Supplementary Figure S1","CODE_MANIFEST_v40.csv","package_v40.py"]))
check("README says 26 code files", "26 files" in rmd and "26 code files" in rmd)
check("README v40 accounting notes", all(k in rmd for k in ["1,170 request list","1,148 + 105","215 in export matrix","445 in separate"]))
check("zip exists", os.path.exists(ZIP))
if os.path.exists(ZIP):
    z = zipfile.ZipFile(ZIP)
    check("zip integrity OK", z.testzip() is None)
    zn = z.namelist()
    for f in ["Cervical_Cancer_Macropinocytosis_Biomolecules_v40_strict.docx","Supplementary_Tables_v40.xlsx","Review_Report_v39_to_v40.docx","README_v40.md","CODE_MANIFEST_v40.csv","figures_supp/Supplementary_Figure_S1.png"]:
        check("zip contains " + f, f in zn)
    check("zip includes 26 code files", sum(1 for x in zn if x.startswith("code/") and not x.endswith("/")) == 26, sum(1 for x in zn if x.startswith("code/") and not x.endswith("/")))
    check("zip includes 34 source tables", sum(1 for x in zn if x.startswith("source_tables/") and x.endswith(".csv")) == 34, sum(1 for x in zn if x.startswith("source_tables/") and x.endswith(".csv")))
    check("zip entries 84", len(zn) == 84, len(zn))
    z.close()

print("\nSUMMARY: PASS=%d FAIL=%d" % (npass, nfail))
if nfail == 0:
    print("RESULT: ALL PASS")
    sys.exit(0)
else:
    print("RESULT: FAILURES PRESENT")
    sys.exit(1)

