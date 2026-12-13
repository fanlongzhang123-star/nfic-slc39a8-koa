"""Stage 7d — report the four full-length membrane systems and clear stale checkpoints."""
import os
import json

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SYSROOT = os.path.join(ROOT, "results", "md", "systems")
NAMES = ["ApoFL", "TasquinimodFL", "MeloxicamFL", "DeferasiroxFL"]
STALE = ["equil.chk", "equil_positions.npy", "production.chk", "production.dcd",
         "production.log", "production_progress.json", "equil_npt1.log",
         "equil_npt2.log", "equil_nvt_small.log"]

print(f"{'system':16s} {'atoms':>7s} {'q':>5s} {'waters':>7s}  ligand")
for n in NAMES:
    d = os.path.join(SYSROOT, n)
    b = json.load(open(os.path.join(d, "build.json")))
    lig = "-"
    p = os.path.join(d, "ligand_splice.json")
    if os.path.exists(p):
        s = json.load(open(p))
        lig = f"{s['n_ligand_atoms']} atoms @ {s['ligand_offset']}"
    print(f"{n:16s} {b['n_atoms']:7d} {b['net_charge_e']:+5.1f} "
          f"{b['waters_removed']:7d}  {lig}")

print("\nremoving stale equilibration artefacts:")
for n in NAMES:
    for f in STALE:
        p = os.path.join(SYSROOT, n, f)
        if os.path.exists(p):
            os.remove(p)
            print(f"  removed {n}/{f}")
print("done")
