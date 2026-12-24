import os, json, subprocess, time, csv
import numpy as np
from scipy.optimize import linear_sum_assignment

root = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v4"
vina = os.path.join(root, "bin", "vina.exe")
dock_dir = os.path.join(root, "05_drug_md", "docking")
lig_dir = os.path.join(root, "05_drug_md", "ligands")
out_dir = os.path.join(root, "05_drug_md", "docking_results")
os.makedirs(out_dir, exist_ok=True)
logf = open(os.path.join(root, "logs", "05c_docking.log"), "w", encoding="utf-8", buffering=1)

receptors = {
    "JAK2_6VN8": {"dir": "JAK2_6VN8", "redock": "baricitinib"},
    "JAK1_4P7E": {"dir": "JAK1_4P7E", "redock": "filgotinib"},
}
# add JAK2_6WTO if receptor.pdbqt was created
if os.path.exists(os.path.join(dock_dir, "JAK2_6WTO", "receptor.pdbqt")):
    receptors["JAK2_6WTO"] = {"dir": "JAK2_6WTO", "redock": "baricitinib"}

ligands = ["baricitinib", "filgotinib", "AZD1480"]
rows = []
for rname, rcfg in receptors.items():
    rdir = os.path.join(dock_dir, rcfg["dir"])
    meta = json.load(open(os.path.join(rdir, "prep_meta.json")))
    rec = os.path.join(rdir, "receptor.pdbqt")
    cx, cy, cz = meta["box_center"]
    sx, sy, sz = meta["box_size"]
    for lig in ligands:
        out_pdbqt = os.path.join(out_dir, f"{rname}__{lig}.pdbqt")
        out_log = os.path.join(out_dir, f"{rname}__{lig}.log")
        cmd = [vina, "--receptor", rec, "--ligand", os.path.join(lig_dir, lig + ".pdbqt"),
               "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz),
               "--size_x", str(sx), "--size_y", str(sy), "--size_z", str(sz),
               "--exhaustiveness", "32", "--num_modes", "20", "--energy_range", "4",
               "--seed", "20261224", "--cpu", "16", "--out", out_pdbqt]
        t0 = time.time()
        logf.write("RUN " + rname + " " + lig + "\n" + " ".join(cmd) + "\n")
        p = subprocess.run(cmd, capture_output=True)
        dt = time.time() - t0
        open(out_log, "wb").write((p.stdout or b"") + b"\n" + (p.stderr or b""))
        logf.write(f"  exit={p.returncode} time={dt:.1f}s\n")
        if p.returncode != 0:
            logf.write("  ERR " + (p.stderr or b"")[-500:].decode("utf-8", "ignore") + "\n")
            continue
        # parse output pdbqt Vina results
        modes = []
        if os.path.exists(out_pdbqt):
            for line in open(out_pdbqt, encoding="utf-8", errors="ignore"):
                if line.startswith("REMARK VINA RESULT"):
                    parts = line.split()
                    modes.append(float(parts[3]))
        best = modes[0] if modes else float("nan")
        rows.append({"receptor": rname, "ligand": lig, "best_affinity_kcal_mol": best,
                     "n_modes": len(modes), "all_affinities": ";".join(f"{x:.2f}" for x in modes),
                     "time_s": round(dt, 1)})
        logf.write(f"  best={best:.2f} modes={len(modes)}\n")

with open(os.path.join(out_dir, "docking_scores.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
logf.write("DONE\n")
logf.close()
print("done", len(rows))

