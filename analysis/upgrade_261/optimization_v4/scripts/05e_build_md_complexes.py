import os, json
import numpy as np
from meeko import PDBQTMolecule, RDKitMolCreate
from rdkit import Chem

root = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v4"
dock_dir = os.path.join(root, "05_drug_md", "docking")
res_dir = os.path.join(root, "05_drug_md", "docking_results")
md_dir = os.path.join(root, "05_drug_md", "md")
os.makedirs(md_dir, exist_ok=True)

pairs = [
    ("JAK2_6VN8", "baricitinib"),
    ("JAK1_4P7E", "filgotinib"),
    ("JAK2_6VN8", "filgotinib"),
    ("JAK1_4P7E", "baricitinib"),
]
for rname, lig in pairs:
    cname = f"{rname}_{lig}"
    cdir = os.path.join(md_dir, cname); os.makedirs(cdir, exist_ok=True)
    # reconstructed ligand with all H from docked PDBQT (first pose = top-ranked)
    pdbqt = os.path.join(res_dir, f"{rname}__{lig}.pdbqt")
    m = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(pdbqt, is_dlg=False))[0]
    m.RemoveAllConformers()
    pm = PDBQTMolecule.from_file(pdbqt, is_dlg=False)
    m2 = RDKitMolCreate.from_pdbqt_mol(pm)[0]
    conf = m2.GetConformer(0)
    # use the original receptor H PDB (without OXT for 6VN8; JAK1 receptor already has OXT? include whatever prepared)
    rec_pdb = os.path.join(dock_dir, rname, "receptor_fixed_H.pdb")
    rec_lines = [l.rstrip("\n") for l in open(rec_pdb) if l.startswith("ATOM")]
    # ligand atom names unique and PDB-safe
    names = []
    counts = {}
    for a in m2.GetAtoms():
        sym = a.GetSymbol()
        counts[sym] = counts.get(sym, 0) + 1
        nm = f"{sym}{counts[sym]}"
        if len(nm) < 4: nm = nm[0] + nm[1:].rjust(3)
        names.append(nm)
    lig_lines = []
    atom_serial_base = 90000
    for i, a in enumerate(m2.GetAtoms()):
        p = conf.GetAtomPosition(i)
        nm = names[i]
        elem = a.GetSymbol()
        # PDB atom name formatting: element left-justified in cols 13-14, right-justified name in 13-16
        aname_field = f"{nm:<4s}" if len(nm) == 4 else f" {nm:<3s}"
        lig_lines.append(
            f"HETATM{atom_serial_base+i:5d} {aname_field} LIG L   1    {p.x:8.3f}{p.y:8.3f}{p.z:8.3f}  1.00  0.00          {elem:>2s}")
    # CONECT records
    conect = []
    for b in m2.GetBonds():
        i = b.GetBeginAtomIdx() + atom_serial_base
        j = b.GetEndAtomIdx() + atom_serial_base
        conect.append(f"CONECT{i:5d}{j:5d}")
    out_pdb = os.path.join(cdir, "complex.pdb")
    with open(out_pdb, "w") as f:
        f.write("\n".join(rec_lines + lig_lines + conect + ["END"]) + "\n")
    # also write ligand-only PDB for reference
    with open(os.path.join(cdir, "ligand_docked_H.pdb"), "w") as f:
        f.write("\n".join(lig_lines + conect + ["END"]) + "\n")
    # save sdf via MolBlock (avoid RDKit unicode path write)
    m2.SetProp("_Name", cname)
    open(os.path.join(cdir, "ligand_docked.sdf"), "w").write(Chem.MolToMolBlock(m2) + "\n$$$$\n")
    print(cname, "receptor lines", len(rec_lines), "ligand atoms", m2.GetNumAtoms(), "bonds", m2.GetNumBonds(), "complex", out_pdb)


