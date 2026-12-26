# -*- coding: utf-8 -*-
"""Full verification of v39 submission package."""
import os, re, csv, hashlib, zipfile, sys
from docx import Document
from openpyxl import load_workbook

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v39_high_density"
MAIN = os.path.join(ROOT, "Cervical_Cancer_Macropinocytosis_Biomolecules_v39_strict.docx")
XLSX = os.path.join(ROOT, "Supplementary_Tables_v39.xlsx")
REPORT = os.path.join(ROOT, "Review_Report_v38_to_v39.docx")
README = os.path.join(ROOT, "README_v39.md")
MANIFEST = os.path.join(ROOT, "CODE_MANIFEST_v39.csv")
ZIP = os.path.join(ROOT, "v39_high_density_package.zip")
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
    return hashlib.sha256(open(path,"rb").read()).hexdigest()

# ---- 0. files
expected_root = [
    "Cervical_Cancer_Macropinocytosis_Biomolecules_v39_strict.docx",
    "Supplementary_Tables_v39.xlsx", "Review_Report_v38_to_v39.docx", "README_v39.md",
    "CODE_MANIFEST_v39.csv", "v39_high_density_package.zip",
    "Figure2_source_values.csv", "Table_S3_MP110_gene_set.csv", "Table_S5_MPscore_genes.csv",
    "code", "figures_main", "figures_supp", "source_tables"]
names = sorted(os.listdir(ROOT))
for f in expected_root:
    check("root contains " + f, os.path.exists(os.path.join(ROOT, f)))
for old in ["Cervical_Cancer_Macropinocytosis_Biomolecules_v38_strict.docx","Supplementary_Tables_v38.xlsx","Review_Report_v37_to_v38.docx","README_v38.md"]:
    check("no v38 old file in v39 root: " + old, not os.path.exists(os.path.join(ROOT, old)))

# ---- 1. main docx
d = Document(MAIN)
ps = [p.text.strip() for p in d.paragraphs]
full = "\n".join(ps)
check("main paragraphs total = 166", len(ps) == 166, len(ps))
check("main paragraphs non-empty = 158", sum(1 for x in ps if x) == 158, sum(1 for x in ps if x))
check("main tables = 3", len(d.tables) == 3, len(d.tables))
dims = [(len(t.rows), len(t.columns)) for t in d.tables]
check("table dims 11x4, 10x4, 41x2", dims == [(11,4),(10,4),(41,2)], dims)
check("inline shapes = 8", len(d.inline_shapes) == 8, len(d.inline_shapes))

# abstract / simple summary / refs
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
banned = ["v38","v37","Figure 5A,B","Figure 5D,E","Figure 5E","subset of nine","No Supplementary Figures",
          "nominally below","nominal only","nominal two-sided","17 of 20","Six comparisons","Four comparisons",
          "triangles indicate","triangles mark","asterisks denote","NS / Nominal","empirical P = 0.002",
          "deleted from this version","were removed from this version","9 screen-positive genes"]
for b in banned:
    check("banned absent: " + b, b not in full)

# required strings
required = ["Table S25","Table S26","Table S27","Table S28","Supplementary Figure S1",
            "transferable evidence-grading workflow","0.316","Holm","nine screen-positive","ACTR2 was null"]
for r in required:
    check("required present: " + r, r in full)

# captions and order
idx = {}
for label in ["Figure 1.","Figure 2.","Figure 3.","Figure 4.","Figure 5.","Figure 6.","Figure 7.","Supplementary Figure S1.","2.7. Evidence Synthesis"]:
    hits = [i for i,x in enumerate(ps) if x.startswith(label)]
    check("exactly one caption/heading: " + label, len(hits) == 1, hits)
    idx[label] = hits[0]
check("caption order Fig1<Fig2<Fig3<Fig4<Fig5<Fig6<Fig7<SuppS1<2.7", all(idx[a] < idx[b] for a,b in zip(["Figure 1.","Figure 2.","Figure 3.","Figure 4.","Figure 5.","Figure 6.","Figure 7.","Supplementary Figure S1."],["Figure 2.","Figure 3.","Figure 4.","Figure 5.","Figure 6.","Figure 7.","Supplementary Figure S1.","2.7. Evidence Synthesis"])))
cap5 = ps[idx["Figure 5."]]
check("Fig5 caption A=boxplots/B=heatmap/C=matched-control", all(k in cap5 for k in ["boxplots","Spearman correlations","matched-control","normal and malignant"]) and "Four-stage" not in cap5)
capS1 = ps[idx["Supplementary Figure S1."]]
check("Supp Fig S1 caption describes four-stage contextual only", all(k in capS1 for k in ["Four-stage same-cohort","contextual description only","no candidate or pathway conclusion"]))
p25 = [p for p in ps if p.startswith("2.5. Four-Stage Spatial Mapping")][0]
check("2.5 heading marks same-cohort contextual supplementary", "Supplementary Context" in p25)
check("2.5 text says moved to Supplementary Figure S1", any("moved to Supplementary Figure S1 as contextual description only, not candidate validation" in p for p in ps))
check("2.5 text no Figure 5A,B reference", "Figure 5A,B" not in full)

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
for fn in ["Supplementary_Figure_S1"]:
    check("supp figure PNG+PDF exist: " + fn, os.path.exists(os.path.join(SUPP, fn+".png")) and os.path.exists(os.path.join(SUPP, fn+".pdf")))
for fn, h in zip(["Fig1_study_design_bulk","Fig2_TCGA_multiomics_survival","Fig3_public_single_cell","Fig4_protein_external_validation","Fig5_spatial_transcriptomics","Fig6_epithelial_sensitivity","Fig7_independent_spatial_validation"], exp_md5[:7]):
    check("file MD5 " + fn, md5(os.path.join(FIG, fn+".png")) == h)
check("file MD5 Supplementary_Figure_S1", md5(os.path.join(SUPP, "Supplementary_Figure_S1.png")) == exp_md5[7])

# ---- 2. workbook
wb = load_workbook(XLSX, read_only=True, data_only=True)
sheetnames = wb.sheetnames
check("workbook 29 sheets = README + S1..S28", len(sheetnames) == 29 and sheetnames[0] == "README" and sheetnames[-4:] == ["S25_NNLS_Simulation_Benchmark","S26_MP110_CSCC_Bulk_Screen","S27_Reproducibility_Map","S28_Multiplicity_Sensitivity"], len(sheetnames))
def dims_of(name):
    ws = wb[name]; return (ws.max_row, ws.max_column)
check("S25 dims 10x17", dims_of("S25_NNLS_Simulation_Benchmark") == (10,17), dims_of("S25_NNLS_Simulation_Benchmark"))
check("S26 dims 111x10", dims_of("S26_MP110_CCSC_Bulk_Screen") if False else dims_of("S26_MP110_CSCC_Bulk_Screen") == (111,10), dims_of("S26_MP110_CSCC_Bulk_Screen"))
check("S27 dims 12x6", dims_of("S27_Reproducibility_Map") == (12,6), dims_of("S27_Reproducibility_Map"))
check("S28 dims 4x9", dims_of("S28_Multiplicity_Sensitivity") == (4,9), dims_of("S28_Multiplicity_Sensitivity"))
# S25 contents
ws = wb["S25_NNLS_Simulation_Benchmark"]
hdr = [ws.cell(1,c).value for c in range(1,18)]
def col(h):
    return hdr.index(h)+1
def val(ws, row, name):
    return ws.cell(row, [ws.cell(1,c).value for c in range(1,ws.max_column+1)].index(name)+1).value
check("S25 n_sim=1000,n_markers=660", val(ws,2,"n_sim") == 1000 and val(ws,2,"n_markers") == 660, (val(ws,2,"n_sim"), val(ws,2,"n_markers")))
check("S25 mean_pearson~0.783/mean_tvd~0.316", abs(float(val(ws,2,"mean_pearson"))-0.783219)<1e-6 and abs(float(val(ws,2,"mean_tvd"))-0.316269)<1e-6)
check("S25 9 compartment rows", sum(1 for r in range(2,11) if ws.cell(r,1).value) == 9)
# S26
ws = wb["S26_MP110_CSCC_Bulk_Screen"]
rows26 = [[ws.cell(r,c).value for c in range(1,11)] for r in range(2, ws.max_row+1)]
hdr26 = [ws.cell(1,c).value for c in range(1,11)]
from collections import Counter
flags = Counter(r[hdr26.index("screen_flag")] for r in rows26)
check("S26 110 genes", len(rows26) == 110, len(rows26))
check("S26 flags 6/3/86/15", flags.get("higher_q110_lt_0.05")==6 and flags.get("lower_q110_lt_0.05")==3 and flags.get("not_significant")==86 and flags.get("not_evaluable_k_lt2_or_missing")==15, flags)
g26 = {r[hdr26.index("gene")]: r for r in rows26}
check("S26 ARPC1B rank2 q~0.0013", g26["ARPC1B"][hdr26.index("rank_among_up_genes")] == 2 and abs(float(g26["ARPC1B"][hdr26.index("q110_random")])-0.001297338)<1e-9)
check("S26 ITGB1 rank4 q~0.00817", g26["ITGB1"][hdr26.index("rank_among_up_genes")] == 4 and abs(float(g26["ITGB1"][hdr26.index("q110_random")])-0.008166591)<1e-9)
check("S26 ACTR2 null q~0.923291", g26["ACTR2"][hdr26.index("screen_flag")] == "not_significant" and abs(float(g26["ACTR2"][hdr26.index("q110_random")])-0.923291)<1e-5, g26["ACTR2"])
# S27
ws = wb["S27_Reproducibility_Map"]
hdr27 = [ws.cell(1,c).value for c in range(1,7)]
rows27 = [[ws.cell(r,c).value for c in range(1,7)] for r in range(2,13)]
fmt = hdr27.index("public_reproducibility"); layer = hdr27.index("layer"); sup = hdr27.index("supports_candidate_claim")
check("S27 11 layers", len(rows27) == 11, len(rows27))
pubvals = [r[fmt] for r in rows27]
check("S27 9 fully public + 1 derived + 1 partial", sum(1 for x in pubvals if str(x).startswith("Fully public")) == 9 and sum(1 for x in pubvals if "Derived results reproducible" in str(x)) == 1 and sum(1 for x in pubvals if str(x).startswith("Partial")) == 1, Counter([str(x).split(':')[0][:20] for x in pubvals]))
partial = [r for r in rows27 if str(r[fmt]).startswith("Partial")]
check("S27 partial layer is four-stage and not support candidate", len(partial) == 1 and "Four-stage" in str(partial[0][layer]) and str(partial[0][sup]).startswith("No"), partial)
check("S27 all rows say No support", all(str(r[sup]).startswith("No") for r in rows27))
# S28
ws = wb["S28_Multiplicity_Sensitivity"]
hdr28 = [ws.cell(1,c).value for c in range(1,10)]
rows28 = [[ws.cell(r,c).value for c in range(1,10)] for r in range(2,5)]
fam = {r[0]: r for r in rows28}
check("S28 3 families", set(fam) == {"four-stage_24","independent_section_27","combined_51"}, set(fam))
exp28 = {"four-stage_24":(24,7,0.134454),"independent_section_27":(27,5,0.211766),"combined_51":(51,12,0.166668)}
for k,(nt,nraw,q) in exp28.items():
    r = fam[k]; ok = (int(r[1])==nt and int(r[3])==nraw and abs(float(r[4])-q)<1e-5 and int(r[5])==0 and float(r[6])==1.0 and int(r[7])==0)
    check("S28 " + k + " match", ok, r)
# README
ws = wb["README"]
readme_rows = {}
for r in range(2, ws.max_row+1):
    readme_rows[str(ws.cell(r,1).value)] = (ws.cell(r,2).value or "", ws.cell(r,3).value or "")
check("README has Table S25..S28", all(k in readme_rows for k in ["Table S25","Table S26","Table S27","Table S28"]))
check("README Supplementary Figures row has Supp Fig S1", "Supplementary Figure S1" in readme_rows.get("Supplementary Figures",("",""))[0])
check("README Version starts v39", str(readme_rows.get("Version",("",""))[0]).startswith("v39"))
check("README S10 no old 0.154 and mentions 0.167", "0.154" not in str(readme_rows.get("Table S10",("",""))[0]) and "0.167" in str(readme_rows.get("Table S10",("",""))[0]))
check("README Version has no old subset claim", "subset of nine" not in str(readme_rows.get("Version",("",""))[0]))
check("README S26 says only two focal candidates", "Only two focal candidates" in str(readme_rows.get("Table S26",("",""))[0]))
wb.close()

# ---- 3. source tables and code
st_files = sorted(os.listdir(ST))
check("source_tables 32 CSVs", len(st_files) == 32 and all(f.endswith(".csv") for f in st_files), len(st_files))
for f in ["v39_NNLS_simulation_benchmark.csv","v39_NNLS_simulation_summary.csv","v39_MP110_CSCC_bulk_screen.csv","v39_reproducibility_map.csv","v39_multiplicity_sensitivity.csv"]:
    check("source table exists: " + f, os.path.exists(os.path.join(ST,f)))
code_files = sorted(os.listdir(CODE))
py_files = [f for f in code_files if f.endswith(".py")]
check("code 19 files (18 py + 1 R)", len(code_files) == 19 and len(py_files) == 18 and "19_export_independent_spatial.R" in code_files, (len(code_files), len(py_files)))
bad_compile = []
for f in py_files:
    try:
        compile(open(os.path.join(CODE,f), encoding="utf-8").read(), f, "exec")
    except Exception as e:
        bad_compile.append((f, str(e)))
check("all Python scripts compile", not bad_compile, bad_compile)
for f in ["benchmark_nnls_v39.py","build_v39_new_tables.py","build_figures_v39.py","build_manuscript_v39.py","build_v39_supp.py","build_review_report_v39.py","verify_v39.py"]:
    check("v39 script present: " + f, f in code_files)

# manifest
check("CODE_MANIFEST_v39.csv exists", os.path.exists(MANIFEST))
man = {}
with open(MANIFEST, encoding="utf-8-sig", newline="") as fh:
    for row in csv.DictReader(fh):
        man[row["relative_path"]] = (int(row["bytes"]), row["sha256"])
expected_manifest_paths = ["code/" + f for f in code_files] + ["source_tables/" + f for f in st_files]
check("manifest lists all code + source_tables", sorted(man.keys()) == sorted(expected_manifest_paths), (len(man), len(expected_manifest_paths)))
mismatch = []
for rel,(sz,h) in man.items():
    p = os.path.join(ROOT, rel.replace("/", os.sep))
    if os.path.getsize(p) != sz or sha256(p) != h:
        mismatch.append(rel)
check("manifest sizes and SHA256 all match", not mismatch, mismatch)

# ---- 4. report, README, zip
check("review report exists and non-empty", os.path.exists(REPORT) and os.path.getsize(REPORT) > 10000)
rd = Document(REPORT); rtxt = "\n".join(p.text for p in rd.paragraphs)
check("report mentions six major items and S28", "六条" in rtxt and "S28" in rtxt and "self" not in rtxt.lower())
check("README_v39.md exists", os.path.exists(README) and os.path.getsize(README) > 5000)
rmd = open(README, encoding="utf-8").read()
check("README contains S25-S28, Supp Fig S1, code manifest", all(k in rmd for k in ["Table S25","Table S26","Table S27","Table S28","Supplementary Figure S1","CODE_MANIFEST_v39.csv"]))
check("zip exists", os.path.exists(ZIP))
if os.path.exists(ZIP):
    z = zipfile.ZipFile(ZIP)
    check("zip integrity OK", z.testzip() is None)
    zn = z.namelist()
    for f in ["Cervical_Cancer_Macropinocytosis_Biomolecules_v39_strict.docx","Supplementary_Tables_v39.xlsx","Review_Report_v38_to_v39.docx","README_v39.md","CODE_MANIFEST_v39.csv","figures_supp/Supplementary_Figure_S1.png"]:
        check("zip contains " + f, f in zn)
    check("zip includes 19 code files", sum(1 for x in zn if x.startswith("code/") and not x.endswith("/")) == 19, sum(1 for x in zn if x.startswith("code/") and not x.endswith("/")))
    check("zip includes 32 source tables", sum(1 for x in zn if x.startswith("source_tables/") and x.endswith(".csv")) == 32, sum(1 for x in zn if x.startswith("source_tables/") and x.endswith(".csv")))
    z.close()

print("\nSUMMARY: PASS=%d FAIL=%d" % (npass, nfail))
if nfail == 0:
    print("RESULT: ALL PASS")
    sys.exit(0)
else:
    print("RESULT: FAILURES PRESENT")
    sys.exit(1)
