import os
p=r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v4\05_drug_md\docking\JAK2_6VN8\receptor_fixed_H.pdb"
out=p.replace("receptor_fixed_H.pdb","receptor_fixed_H_noOXT.pdb")
lines=[l for l in open(p) if not (l.startswith("ATOM") and l[12:16].strip()=="OXT")]
open(out,"w").writelines(lines)
print("wrote",out,len(lines))
