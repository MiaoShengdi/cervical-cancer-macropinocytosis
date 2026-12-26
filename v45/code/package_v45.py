# -*- coding: utf-8 -*-
"""Generate CODE_MANIFEST_v45.csv and v45_high_density_package.zip."""
import os, hashlib, csv, zipfile

ROOT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\08_manuscript\v45_high_density"
MANIFEST = os.path.join(ROOT, "CODE_MANIFEST_v45.csv")
ZIP = os.path.join(ROOT, "v45_high_density_package.zip")

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()

paths = []
for d in ["code", "source_tables", "figures_main", "figures_supp"]:
    for f in sorted(os.listdir(os.path.join(ROOT, d))):
        if f.endswith(".pyc") or f == "__pycache__":
            continue
        full = os.path.join(ROOT, d, f)
        if os.path.isfile(full):
            paths.append(f"{d}/{f}")
for f in sorted(os.listdir(ROOT)):
    full = os.path.join(ROOT, f)
    if os.path.isfile(full) and f not in {"v45_high_density_package.zip", "CODE_MANIFEST_v45.csv"} and not f.endswith(".pyc"):
        paths.append(f)

with open(MANIFEST, "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["relative_path", "bytes", "sha256"])
    for rel in paths:
        full = os.path.join(ROOT, rel.replace("/", os.sep))
        w.writerow([rel, os.path.getsize(full), sha256(full)])

with zipfile.ZipFile(ZIP, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for base, dirs, files in os.walk(ROOT):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for f in files:
            full = os.path.join(base, f)
            rel = os.path.relpath(full, ROOT).replace("\\", "/")
            if rel == "v45_high_density_package.zip" or f.endswith(".pyc"):
                continue
            z.write(full, rel)

print("manifest entries:", len(paths))
print("zip size MB:", round(os.path.getsize(ZIP) / 1e6, 2))
with zipfile.ZipFile(ZIP) as z:
    print("zip entries:", len(z.namelist()), "test:", z.testzip())