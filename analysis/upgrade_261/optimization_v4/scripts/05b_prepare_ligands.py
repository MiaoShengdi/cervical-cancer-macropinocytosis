import os, json
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Crippen
from rdkit.Chem import rdMolDescriptors
from meeko import MoleculePreparation, PDBQTWriterLegacy

root = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v4"
out = os.path.join(root, "05_drug_md", "ligands")
os.makedirs(out, exist_ok=True)

# canonical SMILES taken from RCSB ideal SDF / PubChem, checked to be identical
ligands = {
    "baricitinib": "CCS(=O)(=O)N1CC(CC#N)(n2cc(-c3ncnc4[nH]ccc34)cn2)C1",
    "filgotinib": "O=C(Nc1nc2cccc(-c3ccc(CN4CCS(=O)(=O)CC4)cc3)n2n1)C1CC1",
    "AZD1480": "Cc1cc(Nc2nc(N[C@@H](C)c3ncc(F)cn3)ncc2Cl)[nH]n1",
}
meta = {}
for name, smi in ligands.items():
    m = Chem.MolFromSmiles(smi)
    assert m is not None, name
    mh = Chem.AddHs(m)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = 20261224
    ps.useRandomCoords = True
    cid = AllChem.EmbedMolecule(mh, ps)
    assert cid == 0, name
    AllChem.MMFFOptimizeMolecule(mh, maxIters=2000)
    # SDF
    sdf_fn = os.path.join(out, name + ".sdf")
    mh.SetProp("_Name", name)
    open(sdf_fn, "w").write(Chem.MolToMolBlock(mh) + "\n$$$$\n")
    prep = MoleculePreparation()
    setups = prep.prepare(mh)
    assert len(setups) == 1, name
    pdbqt_txt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    assert ok, (name, err)
    pdbqt_fn = os.path.join(out, name + ".pdbqt")
    open(pdbqt_fn, "w").write(pdbqt_txt)
    meta[name] = {
        "smiles": smi,
        "formula": rdMolDescriptors.CalcMolFormula(m),
        "mw": round(Descriptors.MolWt(m), 2),
        "logp": round(Crippen.MolLogP(m), 2),
        "tpsa": round(rdMolDescriptors.CalcTPSA(m), 1),
        "hbd": rdMolDescriptors.CalcNumHBD(m),
        "hba": rdMolDescriptors.CalcNumHBA(m),
        "rotb": rdMolDescriptors.CalcNumRotatableBonds(m),
        "pdbqt": pdbqt_fn,
        "pdbqt_lines": len(pdbqt_txt.splitlines()),
    }
    print(name, meta[name])
json.dump(meta, open(os.path.join(out, "ligand_meta.json"), "w"), indent=2)



