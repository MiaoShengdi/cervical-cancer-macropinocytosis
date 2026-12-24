import os, json, csv, re
import numpy as np
from scipy.optimize import linear_sum_assignment

root = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v4"
dock_dir = os.path.join(root, "05_drug_md", "docking")
res_dir = os.path.join(root, "05_drug_md", "docking_results")
out_dir = os.path.join(root, "05_drug_md", "tables")
os.makedirs(out_dir, exist_ok=True)

def parse_pdbqt_models(path):
    models = []
    cur = None
    for line in open(path, encoding="utf-8", errors="ignore"):
        if line.startswith("MODEL"):
            cur = []
        elif line.startswith("ENDMDL"):
            if cur is not None: models.append(cur)
            cur = None
        elif cur is not None and (line.startswith("ATOM") or line.startswith("HETATM")):
            try:
                name = line[12:16].strip()
                x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
                elem = line.split()[-1].strip()
                if elem not in ("H","C","N","O","S","F","Cl","Br","I","P","NA","OA","SA","HD","A","C","N","O","S","F","Cl"):
                    # PDBQT auto types may be A, C, N, OA, HD etc
                    pass
                cur.append((name, x, y, z, elem))
            except Exception:
                pass
    return models

def parse_crystal(path):
    atoms = []
    for line in open(path):
        if line.startswith("HETATM") or line.startswith("ATOM"):
            aname = line[12:16].strip(); elem = line[76:78].strip()
            x=float(line[30:38]); y=float(line[38:46]); z=float(line[46:54])
            if elem != "H":
                atoms.append((aname, x, y, z, elem))
    return atoms

def elem_from_pdbqt(line):
    # last token in PDBQT is AutoDock type (C, OA, NA, HD, SA, Cl, F, etc)
    t = line.split()[-1].strip()
    if t in ("C","A"): return "C"
    if t in ("N","NA"): return "N"
    if t in ("O","OA"): return "O"
    if t in ("S","SA"): return "S"
    if t in ("H","HD","HS"): return "H"
    if t in ("F","Cl","CL","Br","BR","I","P"): return t.capitalize()
    return t

def parse_models2(path):
    models=[]; cur=None; coords=[]
    for line in open(path, encoding="utf-8", errors="ignore"):
        if line.startswith("MODEL"):
            cur=[]
        elif line.startswith("ENDMDL"):
            if cur is not None and cur: models.append(cur)
            cur=None
        elif cur is not None and (line.startswith("ATOM") or line.startswith("HETATM")):
            try:
                x=float(line[30:38]); y=float(line[38:46]); z=float(line[46:54])
                t=line.split()[-1].strip()
                e=elem_from_pdbqt(line)
                if e!="H":
                    cur.append((x,y,z,e))
            except Exception:
                pass
    return models

def rmsd_hungarian(cryst, dock):
    c_by={}; d_by={}
    for _,x,y,z,e in cryst: c_by.setdefault(e,[]).append([x,y,z])
    for x,y,z,e in dock: d_by.setdefault(e,[]).append([x,y,z])
    if sorted((k,len(v)) for k,v in c_by.items()) != sorted((k,len(v)) for k,v in d_by.items()):
        return float("nan"), {k:(len(c_by.get(k,[])),len(d_by.get(k,[]))) for k in set(c_by)|set(d_by)}
    sq=0; n=0
    for e in c_by:
        C=np.array(c_by[e]); D=np.array(d_by[e])
        cost=((C[:,None,:]-D[None,:,:])**2).sum(axis=2)
        ri,ci=linear_sum_assignment(cost)
        sq += cost[ri,ci].sum(); n += len(ri)
    return float(np.sqrt(sq/n)), {k:len(c_by[k]) for k in c_by}

rows=[]
for rname, lig in [("JAK2_6VN8","baricitinib"),("JAK1_4P7E","filgotinib")]:
    crystal=parse_crystal(os.path.join(dock_dir, rname, "crystal_ligand_heavy.pdb"))
    models=parse_models2(os.path.join(res_dir, f"{rname}__{lig}.pdbqt"))
    for i,m in enumerate(models[:5]):
        rms, counts = rmsd_hungarian(crystal, m)
        print(rname, lig, "mode", i+1, "n_models", len(models), "RMSD", round(rms,3), counts)
        rows.append({"receptor":rname,"redock_ligand":lig,"mode":i+1,"rmsd_to_crystal_A":round(rms,3)})
with open(os.path.join(out_dir,"redocking_rmsd.csv"),"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
# summarize scores
scores=list(csv.DictReader(open(os.path.join(res_dir,"docking_scores.csv"))))
for r in scores:
    print(r["receptor"], r["ligand"], r["best_affinity_kcal_mol"])

