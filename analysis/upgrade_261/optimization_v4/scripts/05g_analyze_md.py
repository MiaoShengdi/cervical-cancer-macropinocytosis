import os, json, shutil, tempfile
import numpy as np
import pandas as pd
import MDAnalysis as mda
from scipy.spatial import cKDTree

root = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v4"
mdroot = os.path.join(root, "05_drug_md", "md")
outdir = os.path.join(root, "05_drug_md", "tables")
os.makedirs(outdir, exist_ok=True)
complexes = ["JAK2_6VN8_baricitinib","JAK1_4P7E_filgotinib","JAK2_6VN8_filgotinib","JAK1_4P7E_baricitinib"]

def kabsch(P, Q):
    # align mobile P onto reference Q
    pc = P.mean(axis=0); qc = Q.mean(axis=0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = qc - R @ pc
    return R, t

rows = []; summaries = []
for c in complexes:
    cdir = os.path.join(mdroot, c)
    top = os.path.join(cdir, "complex.pdb")
    dcd = os.path.join(cdir, "traj.dcd")
    summary_json = os.path.join(cdir, "md_summary.json")
    if not (os.path.exists(top) and os.path.exists(dcd)):
        print("MISSING", c); continue
    # MDAnalysis/libdcd cannot open DCD paths containing Chinese characters on Windows
    # (misleading "premature EOF"); copy the DCD to an ASCII-only temp path first.
    dcd_ascii_dir = r"C:\Users\miaos\AppData\Local\Temp\md_dcd_ascii"
    os.makedirs(dcd_ascii_dir, exist_ok=True)
    dcd_ascii = os.path.join(dcd_ascii_dir, c + ".dcd")
    shutil.copy2(dcd, dcd_ascii)
    u = mda.Universe(top, dcd_ascii)
    ref = mda.Universe(top)
    ca_sel = "protein and name CA"
    lig_sel = "resname LIG and not name H*"
    prot_heavy_sel = "protein and not name H*"
    ca_u = u.select_atoms(ca_sel); ca_r = ref.select_atoms(ca_sel)
    lig_u = u.select_atoms(lig_sel); lig_r = ref.select_atoms(lig_sel)
    ph_u = u.select_atoms(prot_heavy_sel); ph_r = ref.select_atoms(prot_heavy_sel)
    print(c, "frames", len(u.trajectory), "CA", len(ca_u), "lig heavy", len(lig_u), "protein heavy", len(ph_u))
    if len(u.trajectory) == 0:
        print(" no frames yet"); continue
    Qca = ca_r.positions.astype(float)
    Qlig = lig_r.positions.astype(float)
    ref_loaded = False
    for i, ts in enumerate(u.trajectory):
        # DCD has no reliable time metadata; frame i (1-based) corresponds to i*1 ps
        # because reporters were attached before equilibration and wrote every 500 steps (1 ps).
        t_ps = float(i + 1)
        Pca = ca_u.positions.astype(float)
        Plig = lig_u.positions.astype(float)
        R, t = kabsch(Pca, Qca)
        lig_aln = (R @ Plig.T).T + t
        ca_aln = (R @ Pca.T).T + t
        lig_rmsd = float(np.sqrt(np.mean(np.sum((lig_aln - Qlig)**2, axis=1))))
        ca_rmsd = float(np.sqrt(np.mean(np.sum((ca_aln - Qca)**2, axis=1))))
        # contacts (protein heavy atoms aligned to the same reference frame as ligand)
        ph_aln = (R @ ph_u.positions.astype(float).T).T + t
        tree = cKDTree(ph_aln)
        d, _ = tree.query(lig_aln, k=1)
        contacts = int((d <= 4.5).sum())
        mind = float(d.min())
        rows.append(dict(complex=c, frame=i+1, time_ps=round(t_ps,3), phase=("equil" if t_ps<=5.0 else "production"),
                         ligand_rmsd_A=round(lig_rmsd,4), protein_ca_rmsd_A=round(ca_rmsd,4),
                         ligand_contacts_4p5A=contacts, ligand_min_dist_A=round(mind,3)))
    dfc = pd.DataFrame([r for r in rows if r["complex"]==c])
    prod = dfc[dfc["phase"]=="production"]
    use = prod if len(prod)>0 else dfc
    sj = json.load(open(summary_json)) if os.path.exists(summary_json) else {}
    summaries.append(dict(
        complex=c, receptor=c.split("_")[0]+"_"+c.split("_")[1], ligand=c.split("_")[-1],
        n_frames_total=len(dfc), n_frames_production=len(prod),
        production_ps=use["time_ps"].max()-5.0 if len(prod) else np.nan,
        ligand_rmsd_mean=round(use["ligand_rmsd_A"].mean(),3),
        ligand_rmsd_sd=round(use["ligand_rmsd_A"].std(ddof=1),3) if len(use)>1 else np.nan,
        ligand_rmsd_median=round(use["ligand_rmsd_A"].median(),3),
        ligand_rmsd_final=round(use["ligand_rmsd_A"].iloc[-1],3),
        ligand_rmsd_max=round(use["ligand_rmsd_A"].max(),3),
        pct_frames_lt2A=round((use["ligand_rmsd_A"]<2).mean()*100,1),
        pct_frames_lt3A=round((use["ligand_rmsd_A"]<3).mean()*100,1),
        protein_ca_rmsd_mean=round(use["protein_ca_rmsd_A"].mean(),3),
        protein_ca_rmsd_final=round(use["protein_ca_rmsd_A"].iloc[-1],3),
        mean_ligand_contacts_4p5A=round(use["ligand_contacts_4p5A"].mean(),1),
        production_seconds=sj.get("production_seconds"), ns_per_day=sj.get("ns_per_day"),
        final_potential_energy_kj_mol=sj.get("final_potential_energy_kj_mol"), platform=sj.get("platform")
    ))
    print(" ", summaries[-1])
pd.DataFrame(rows).to_csv(os.path.join(outdir, "table_MD_timeseries.csv"), index=False)
pd.DataFrame(summaries).to_csv(os.path.join(outdir, "table_MD_summary.csv"), index=False)
print("saved tables to", outdir)
