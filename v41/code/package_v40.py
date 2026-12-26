# -*- coding: utf-8 -*-
"""Build CODE_MANIFEST_v40.csv and v40_high_density_package.zip."""
import os, csv, hashlib, zipfile

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v40_high_density"
CODE = os.path.join(ROOT, "code")
ST = os.path.join(ROOT, "source_tables")
MANIFEST = os.path.join(ROOT, "CODE_MANIFEST_v40.csv")
ZIP = os.path.join(ROOT, "v40_high_density_package.zip")

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

rows = []
for sub, base in [("code", CODE), ("source_tables", ST)]:
    for fn in sorted(os.listdir(base)):
        p = os.path.join(base, fn)
        if os.path.isfile(p):
            rows.append({"relative_path": sub + "/" + fn, "bytes": os.path.getsize(p), "sha256": sha256(p)})
with open(MANIFEST, "w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["relative_path", "bytes", "sha256"])
    w.writeheader(); w.writerows(rows)
print("manifest rows", len(rows))

root_files = [
    "Cervical_Cancer_Macropinocytosis_Biomolecules_v40_strict.docx",
    "Supplementary_Tables_v40.xlsx",
    "Review_Report_v39_to_v40.docx",
    "README_v40.md",
    "CODE_MANIFEST_v40.csv",
    "Figure2_source_values.csv",
    "Table_S3_MP110_gene_set.csv",
    "Table_S5_MPscore_genes.csv",
]
if os.path.exists(ZIP):
    os.remove(ZIP)
with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
    for fn in root_files:
        z.write(os.path.join(ROOT, fn), fn)
    for sub in ["figures_main", "figures_supp", "source_tables", "code"]:
        base = os.path.join(ROOT, sub)
        for fn in sorted(os.listdir(base)):
            p = os.path.join(base, fn)
            if os.path.isfile(p):
                z.write(p, sub + "/" + fn)
print("zip written", ZIP, os.path.getsize(ZIP))
with zipfile.ZipFile(ZIP) as z:
    bad = z.testzip()
    print("zip testzip", bad, "entries", len(z.namelist()))
