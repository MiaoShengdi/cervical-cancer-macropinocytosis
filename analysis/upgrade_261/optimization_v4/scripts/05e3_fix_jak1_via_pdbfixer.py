import os, io
from pdbfixer import PDBFixer
from openmm.app import PDBFile
mdroot=r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v4\05_drug_md\md"
for c in ["JAK1_4P7E_filgotinib","JAK1_4P7E_baricitinib"]:
    cdir=os.path.join(mdroot,c)
    src=os.path.join(cdir,"complex_chainbreak.pdb")
    lines=open(src).read().splitlines()
    prot=[l for l in lines if l.startswith("ATOM")]
    lig=[l for l in lines if l.startswith("HETATM")]
    conect=[l for l in lines if l.startswith("CONECT")]
    tmp=os.path.join(cdir,"_protein_chainbreak.pdb")
    open(tmp,"w").write("\n".join(prot+["END"])+"\n")
    fixer=PDBFixer(filename=tmp)
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingResidues(); print(c,"missingRes", {k:len(v) for k,v in fixer.missingResidues.items()})
    fixer.missingResidues={}
    fixer.findNonstandardResidues(); print(" nonstd",[(r.name,r.id) for r,_ in fixer.nonstandardResidues])
    fixer.findMissingAtoms(); print(" missingAtoms",len(fixer.missingAtoms),"terminals",len(fixer.missingTerminals))
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.0)
    fixed_lines=[]
    buf=io.StringIO()
    PDBFile.writeFile(fixer.topology, fixer.positions, buf, keepIds=True)
    fixed_lines=[l for l in buf.getvalue().splitlines() if l.startswith("ATOM")]
    # combine
    out=fixed_lines+lig+conect+["END"]
    outfn=os.path.join(cdir,"complex_fixed.pdb")
    open(outfn,"w").write("\n".join(out)+"\n")
    print(" wrote",outfn,"protein atoms",len(fixed_lines),"lig",len(lig))
