import os, numpy as np
mdroot=r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v4\05_drug_md\md"
for c in ["JAK1_4P7E_filgotinib","JAK1_4P7E_baricitinib"]:
    p=os.path.join(mdroot,c,"complex.pdb")
    lines=open(p).read().splitlines()
    blocks=[]; lig=[]; conect=[]
    for ln in lines:
        if ln.startswith("ATOM"):
            key=(ln[21],ln[22:27])
            if not blocks or blocks[-1][0]!=key: blocks.append([key,[]])
            blocks[-1][1].append(ln)
        elif ln.startswith("HETATM"):
            lig.append(ln)
        elif ln.startswith("CONECT"):
            conect.append(ln)
    # determine break residue starts
    breaks=set()
    prev_C=None
    for idx,(key,atoms) in enumerate(blocks):
        N=C=None
        for a in atoms:
            an=a[12:16].strip()
            if an=="N": N=np.array([float(a[30:38]),float(a[38:46]),float(a[46:54])])
            if an=="C": C=np.array([float(a[30:38]),float(a[38:46]),float(a[46:54])])
        if prev_C is not None and N is not None and np.linalg.norm(N-prev_C)>1.5:
            breaks.add(idx)
        prev_C=C
    print(c,"blocks",len(blocks),"breaks at",sorted(breaks))
    chains="ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    seg=0; out=[]; prev_chain=None
    for idx,(key,atoms) in enumerate(blocks):
        if idx in breaks: seg+=1
        ch=chains[seg]
        if prev_chain is not None and ch!=prev_chain:
            last=out[-1] if out else ""
            out.append(f"TER")
        out.extend([a[:21]+ch+a[22:] for a in atoms])
        prev_chain=ch
    out.append("TER"); out.extend(lig); out.extend(conect); out.append("END")
    outfn=os.path.join(mdroot,c,"complex_chainbreak.pdb")
    open(outfn,"w").write("\n".join(out)+"\n")
    print(" wrote",outfn)
