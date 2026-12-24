# -*- coding: utf-8 -*-
# Build v3 delivery zip (UTF-8 filenames, excludes previews/temp/large external data)
import os, zipfile

base = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v3"
out_zip = os.path.join(base, "06_integration_v3", "宫颈癌巨胞饮课题_261升级版_v3补完优化交付包.zip")

files = []
def add_dir(rel, exts=None, recursive=True):
    d = os.path.join(base, rel)
    for dp, dn, fn in os.walk(d):
        for f in sorted(fn):
            if f.startswith("_") or f.endswith(".tmp"):
                continue
            if exts and os.path.splitext(f)[1].lower() not in exts:
                continue
            p = os.path.join(dp, f)
            files.append((p, os.path.relpath(p, base).replace("\\", "/")))

# report + README + figure/table integration
for f in ["宫颈癌巨胞饮课题_261升级版_v3补完优化报告.md",
          "宫颈癌巨胞饮课题_261升级版_v3补完优化报告.html",
          "宫颈癌巨胞饮课题_261升级版_v3补完优化报告.pdf",
          "README_v3_交付说明.md",
          "tables/edge_evidence_table_v3.csv"]:
    p = os.path.join(base, "06_integration_v3", f)
    if os.path.exists(p):
        files.append((p, "06_integration_v3/" + f))
    else:
        print("MISSING:", p)
add_dir("06_integration_v3/figures")
# module tables
add_dir("01_firth_cox/tables")
add_dir("02_brd_mapping/tables")
add_dir("03_module_calibration/tables")
add_dir("04_cellchat_perm_network/tables")
# public inputs
add_dir("07_misc/inputs")
# scripts (exclude temp test script)
for f in ["01_firth_cox.R", "02_map_brd_names.py", "03_module_random_calibration.R",
          "04_cellchat_perm_and_network_stability.R", "05_v3_figures.R",
          "06_build_v3_evidence.R", "07_md_to_pdf_v3.py", "08_make_bundle.py"]:
    p = os.path.join(base, "scripts", f)
    if os.path.exists(p):
        files.append((p, "scripts/" + f))

seen = set(); uniq = []
for p, rel in files:
    if rel in seen: continue
    seen.add(rel); uniq.append((p, rel))
with zipfile.ZipFile(out_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    for p, rel in uniq:
        z.write(p, rel)
print("entries:", len(uniq), "size MB:", round(os.path.getsize(out_zip)/1024/1024, 2))