"""Stage 8 — route A: re-dock the 42-compound library against the FULL-LENGTH SLC39A8 model.

Motivation
----------
The original screen (`run_slc39a8_docking.py`) used `SLC39A8_TM_core`, a construct
with residues 224-296 deleted because that loop sits in the pore vestibule. The
deletion is not physically realisable in unrestrained MD (the two remaining
segments share no covalent link), so the docking premise must be re-tested on the
contiguous AlphaFold model.

Both receptors share the same coordinate frame (max CA deviation 0.000000 nm), so
the original grid box transfers exactly: centre (-5.48, -0.97, 8.32) A,
size 24 x 24 x 26 A, exhaustiveness 12, seed 42, num_modes 9.

Output: results/docking_full/{redock_scores.csv, poses/}
"""
import os
import json
import subprocess
import shutil
import numpy as np
import pandas as pd
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
DOCK = os.path.join(RES, "docking")
OUT = os.path.join(RES, "docking_full")
POSES = os.path.join(OUT, "poses")
os.makedirs(POSES, exist_ok=True)

VINA = os.path.join(DOCK, "vina_1.2.5_win.exe")
FULL_PDB = os.path.join(RES, "md", "receptor_full_prepared.pdb")
FULL_PDBQT = os.path.join(OUT, "receptor_full.pdbqt")
LIG_DIR = os.path.join(DOCK, "ligands")

CENTER = (-5.48, -0.97, 8.32)
BOX = (24, 24, 26)
EXHAUSTIVENESS = 12
SEED = 42
NUM_MODES = 9


def strip_hydrogens(src, dst):
    keep = []
    for line in open(src):
        if line.startswith(("ATOM", "HETATM")):
            if line[76:78].strip() == "H" or line[12:16].strip().startswith("H"):
                continue
            keep.append(line)
        elif line.startswith(("TER", "END")):
            keep.append(line)
    open(dst, "w").writelines(keep)
    return dst


def prepare_receptor():
    raw = os.path.join(OUT, "receptor_full_noH.pdb")
    strip_hydrogens(FULL_PDB, raw)
    cmd = ["obabel", raw, "-O", FULL_PDBQT, "-xr", "-p", "7.4"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if not os.path.exists(FULL_PDBQT):
        raise RuntimeError(f"obabel failed: {r.stderr[-500:]}")
    print(f"[receptor] {FULL_PDBQT} ({os.path.getsize(FULL_PDBQT):,} bytes)")


def dock_one(lig_pdbqt, name):
    out_pdbqt = os.path.join(POSES, f"{name}_out.pdbqt")
    cmd = [
        VINA, "--receptor", FULL_PDBQT, "--ligand", lig_pdbqt,
        "--center_x", f"{CENTER[0]:.3f}", "--center_y", f"{CENTER[1]:.3f}",
        "--center_z", f"{CENTER[2]:.3f}",
        "--size_x", str(BOX[0]), "--size_y", str(BOX[1]), "--size_z", str(BOX[2]),
        "--exhaustiveness", str(EXHAUSTIVENESS), "--num_modes", str(NUM_MODES),
        "--seed", str(SEED), "--cpu", "2", "--out", out_pdbqt,
    ]
    r = subprocess.run(cmd, capture_output=True, text=True)
    best = None
    for line in r.stdout.splitlines():
        parts = line.split()
        if len(parts) >= 4 and parts[0] == "1":
            try:
                best = float(parts[1])
            except ValueError:
                pass
            break
    return name, best, (r.stdout + r.stderr)[-300:]


def main():
    prepare_receptor()
    lib = pd.read_csv(os.path.join(DOCK, "ligand_library.csv"))
    lig_files = []
    for nm in lib["Name"]:
        safe = str(nm).replace(" ", "_")
        p = os.path.join(LIG_DIR, f"{safe}.pdbqt")
        if os.path.exists(p):
            lig_files.append((p, safe))
    print(f"[ligands] {len(lig_files)}/{len(lib)} pdbqt files found")

    results = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(dock_one, p, nm): nm for p, nm in lig_files}
        for i, fut in enumerate(as_completed(futs), 1):
            nm, best, log = fut.result()
            results.append({"Name": nm, "Vina_full": best})
            print(f"  [{i:2d}/{len(futs)}] {nm:28s} {best if best is not None else 'FAIL'}",
                  flush=True)

    df = pd.DataFrame(results)
    trim = pd.read_csv(os.path.join(DOCK, "slc39a8_vina_screening_results.csv"))
    name_col = "Name" if "Name" in trim.columns else trim.columns[0]
    trim = trim[[name_col, "Vina_Affinity_kcal", "QED", "LE"]].rename(
        columns={name_col: "Name", "Vina_Affinity_kcal": "Vina_trimmed"})
    trim["Name"] = trim["Name"].astype(str).str.replace(" ", "_")
    merged = df.merge(trim, on="Name", how="left")
    merged["delta_kcal"] = merged["Vina_full"] - merged["Vina_trimmed"]
    merged = merged.sort_values("Vina_full")
    merged.to_csv(os.path.join(OUT, "redock_scores.csv"), index=False)
    print("\n=== top of full-length re-dock ===")
    print(merged.head(15).to_string(index=False))
    print(f"\n[summary] median shift = {merged['delta_kcal'].median():.3f} kcal/mol; "
          f"n worse = {(merged['delta_kcal'] > 0.5).sum()}")


if __name__ == "__main__":
    main()
