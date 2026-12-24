import os, sys, json, time, argparse, csv
import numpy as np
from openmm.app import PDBFile, Simulation, DCDReporter, StateDataReporter
from openmm import unit, app, LangevinMiddleIntegrator, Platform
from openmmforcefields.generators import SystemGenerator
from openff.toolkit import Molecule
from rdkit import Chem
from rdkit.Chem import AllChem

root = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v4"
md_root = os.path.join(root, "05_drug_md", "md")

ap = argparse.ArgumentParser()
ap.add_argument("--complex", default="JAK2_6VN8_baricitinib")
ap.add_argument("--ps", type=float, default=100.0)
ap.add_argument("--equil-ps", type=float, default=5.0)
ap.add_argument("--seed", type=int, default=20261224)
ap.add_argument("--threads", type=int, default=16)
ap.add_argument("--cutoff", type=float, default=1.2, help="nonbonded cutoff in nm (implicit solvent CutoffNonPeriodic)")
ap.add_argument("--min-iter", type=int, default=100)
args = ap.parse_args()

cdir = os.path.join(md_root, args.complex)
pdb = PDBFile(os.path.join(cdir, "complex.pdb"))
txt = open(os.path.join(cdir, "ligand_docked.sdf"), encoding="utf-8").read()
m = Chem.MolFromMolBlock(txt, removeHs=False)
AllChem.ComputeGasteigerCharges(m)
qs = np.nan_to_num(np.array([float(a.GetProp("_GasteigerCharge")) for a in m.GetAtoms()]))
ofm = Molecule.from_rdkit(m, allow_undefined_stereo=True)
ofm.partial_charges = qs * unit.elementary_charge

sg = SystemGenerator(
    forcefields=["amber14-all.xml", "implicit/gbn2.xml"],
    small_molecule_forcefield="openff-2.2.0",
    molecules=[ofm],
    forcefield_kwargs={"constraints": app.HBonds, "rigidWater": True, "removeCMMotion": False},
    nonperiodic_forcefield_kwargs={"nonbondedMethod": app.CutoffNonPeriodic, "nonbondedCutoff": args.cutoff * unit.nanometer},
)
system = sg.create_system(pdb.topology)
# identify ligand atoms for reporting
lig_atoms = [a.index for r in pdb.topology.residues() if r.name == "LIG" for a in r.atoms()]
rec_ca = [a.index for a in pdb.topology.atoms() if a.name == "CA"]

# load CPU plugin from ASCII path (OpenMM LoadLibrary fails on Chinese path)
cpu_plugin = r"C:\Users\miaos\AppData\Local\Temp\openmm_cpu_plugin\OpenMMCPU.dll"
try:
    Platform.loadPluginLibrary(cpu_plugin)
except Exception as e:
    print("CPU plugin load note:", e, flush=True)
platform = Platform.getPlatformByName("CPU")
props = {"Threads": str(args.threads)} if "Threads" in platform.getPropertyNames() else {}
print("platform", platform.getName(), props, "particles", system.getNumParticles(), "lig_atoms", len(lig_atoms), flush=True)
integrator = LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
simulation = Simulation(pdb.topology, system, integrator, platform, props)
simulation.context.setPositions(pdb.positions)
print("initial energy", simulation.context.getState(getEnergy=True).getPotentialEnergy(), flush=True)
t0 = time.time()
simulation.minimizeEnergy(tolerance=100 * unit.kilojoule_per_mole / unit.nanometer, maxIterations=args.min_iter)
print("minimized in %.1fs" % (time.time() - t0), "E", simulation.context.getState(getEnergy=True).getPotentialEnergy(), flush=True)
simulation.context.setVelocitiesToTemperature(300 * unit.kelvin, args.seed)
simulation.context.applyConstraints(1e-5)

# reporters / production
dt = 0.002  # ps
equil_steps = int(round(args.equil_ps / dt))
prod_steps = int(round(args.ps / dt))
frame_interval = max(1, int(round(1.0 / dt)))  # every 1 ps
simulation.reporters.append(StateDataReporter(os.path.join(cdir, "md_state.csv"), frame_interval,
    step=True, time=True, potentialEnergy=True, kineticEnergy=True, temperature=True, speed=True))
simulation.reporters.append(DCDReporter(os.path.join(cdir, "traj.dcd"), frame_interval))
t1 = time.time()
simulation.step(equil_steps)
print("equil done %.1fs" % (time.time() - t1), flush=True)
t2 = time.time()
simulation.step(prod_steps)
elapsed = time.time() - t2
state = simulation.context.getState(getPositions=True, getEnergy=True)
with open(os.path.join(cdir, "final.pdb"), "w") as f:
    PDBFile.writeFile(simulation.topology, state.getPositions(), f)
summary = {
    "complex": args.complex, "production_ps": args.ps, "equilibration_ps": args.equil_ps,
    "timestep_fs": 2.0, "frames_saved": int(prod_steps // frame_interval),
    "production_seconds": round(elapsed, 2), "ns_per_day": round(args.ps / 1000.0 / (elapsed / 86400.0), 2) if elapsed > 0 else None,
    "final_potential_energy_kj_mol": round(float(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)), 2),
    "platform": platform.getName(), "threads": args.threads,
    "forcefields": "protein: amber14-all + implicit/gbn2; ligand: openff-2.2.0 + Gasteiger charges",
}
json.dump(summary, open(os.path.join(cdir, "md_summary.json"), "w"), indent=2)
print("DONE", json.dumps(summary), flush=True)



