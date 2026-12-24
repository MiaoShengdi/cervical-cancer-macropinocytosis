import os, zipfile
root = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v4"
out = os.path.join(root, "06_integration", "宫颈癌巨胞饮课题_261升级版_v4深化交付包.zip")
out_abs = os.path.abspath(out)
include_dirs = ["01_tcga_multiomics","02_pathway_tf","03_ligand_consensus","04_external_validation","05_drug_md","06_integration","logs","scripts"]
def keep(rel):
    rel = rel.replace("\\","/")
    if rel.endswith("/traj.dcd") or rel.endswith(".tmp"): return False
    if rel.endswith("_v4深化交付包.zip"): return False
    if rel.startswith("04_external_validation/depmap/CRISPRGeneEffect.csv"): return False
    if rel.startswith("04_external_validation/depmap/Model.csv"): return True
    if rel.startswith("05_drug_md/md/") and rel.endswith("complex_orig_false_peptide_bonds.pdb"): return False
    return True
files=[]
for d in include_dirs:
    base=os.path.join(root,d)
    if not os.path.exists(base): continue
    for dirpath, dirs, fs in os.walk(base):
        for f in fs:
            full=os.path.join(dirpath,f); rel=os.path.relpath(full,root).replace("\\","/")
            if os.path.abspath(full) == out_abs: continue
            if keep(rel): files.append((full,rel))
with zipfile.ZipFile(out,"w",zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for full,rel in files:
        z.write(full,rel)
print("zip", out, "files", len(files), "MB", round(os.path.getsize(out)/1024/1024,2))
