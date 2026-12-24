import os, json
import numpy as np
from Bio.PDB import PDBParser, PDBIO, Structure, Model, Chain, Residue, Atom
from pdbfixer import PDBFixer
from openmm.app import PDBFile

root = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v4"
struct_dir = os.path.join(root, "05_drug_md", "structures")
out_dir = os.path.join(root, "05_drug_md", "docking")
os.makedirs(out_dir, exist_ok=True)

configs = {
    "JAK2_6WTO": {"pdb": "6WTO.pdb", "chain": "A", "lig": "3JW"},
    "JAK1_4P7E": {"pdb": "4P7E.pdb", "chain": "A", "lig": "2HB"},
    "JAK2_6VN8": {"pdb": "6VN8.pdb", "chain": "A", "lig": "3JW"},
}
std_res = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
parser = PDBParser(QUIET=True)

for name, cfg in configs.items():
    pdb_path = os.path.join(struct_dir, cfg["pdb"])
    out_sub = os.path.join(out_dir, name)
    os.makedirs(out_sub, exist_ok=True)
    s = parser.get_structure("x", pdb_path)[0]
    chain = s[cfg["chain"]]
    # extract clean protein chain, convert PTR->TYR, keep altloc blank or A
    clean = Structure.Structure("clean")
    model = Model.Model(0)
    newchain = Chain.Chain(chain.id)
    model.add(newchain)
    clean.add(model)
    for res in chain:
        rn = res.resname.strip()
        if rn not in std_res and rn != "PTR":
            continue
        if rn == "PTR":
            res.resname = "TYR"
            for atom in list(res):
                if atom.name.strip() in ("P", "O1P", "O2P", "O3P"):
                    res.detach_child(atom.id)
        # keep only one altloc
        for atom in list(res):
            alt = atom.altloc
            if alt not in (" ", "A"):
                res.detach_child(atom.id)
            else:
                atom.altloc = " "
                atom.occupancy = 1.0
        # remove OXT? keep
        newchain.add(res.copy())
    raw_fn = os.path.join(out_sub, "receptor_clean_raw.pdb")
    io = PDBIO(); io.set_structure(clean); io.save(raw_fn)
    # extract crystal ligand heavy atoms
    lig_atoms = []
    for res in chain:
        if res.resname.strip() == cfg["lig"]:
            hetfield = "HETATM"
            # use only one residue instance
            if not lig_atoms:
                pass
            for atom in res:
                if atom.element.strip() == "H" or atom.name.strip().startswith("H"):
                    continue
                if atom.altloc not in (" ", "A"):
                    continue
                lig_atoms.append((res.id[1], atom.name.strip(), atom.element.strip(), atom.coord.copy()))
    # write crystal ligand PDB block
    lig_lines = []
    serial = 1
    for rid, aname, elem, xyz in lig_atoms:
        lig_lines.append(
            f"HETATM{serial:5d} {aname:<4s}{cfg['lig']:>3s} A{rid:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  1.00          {elem:>2s}\n")
        serial += 1
    lig_fn = os.path.join(out_sub, "crystal_ligand_heavy.pdb")
    with open(lig_fn, "w") as f:
        f.writelines(lig_lines)
        f.write("END\n")
    coords = np.array([a[3] for a in lig_atoms])
    center = coords.mean(axis=0)
    # PDBFixer: add missing atoms + hydrogens
    fixer = PDBFixer(filename=raw_fn)
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingResidues()
    print(name, "missingResidues:", {k: len(v) for k, v in fixer.missingResidues.items()})
    # avoid adding long missing loops; drop missing residue insertions except maybe 0
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    print(name, "nonstandard:", [(r.name, r.id) for r, _ in fixer.nonstandardResidues])
    fixer.findMissingAtoms()
    print(name, "missing atoms residues:", len(fixer.missingAtoms), "missing terminals:", len(fixer.missingTerminals))
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.0)
    fixed_fn = os.path.join(out_sub, "receptor_fixed_H.pdb")
    with open(fixed_fn, "w") as f:
        PDBFile.writeFile(fixer.topology, fixer.positions, f, keepIds=False)
    meta = {
        "pdb": cfg["pdb"], "chain": cfg["chain"], "ligand": cfg["lig"],
        "receptor_raw": raw_fn, "receptor_fixed_H": fixed_fn,
        "crystal_ligand_pdb": lig_fn,
        "ligand_heavy_atoms": len(lig_atoms),
        "box_center": [round(float(x), 3) for x in center],
        "box_size": [24.0, 24.0, 24.0],
    }
    with open(os.path.join(out_sub, "prep_meta.json"), "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2)
    print(name, "OK", meta["ligand_heavy_atoms"], "center", meta["box_center"])
