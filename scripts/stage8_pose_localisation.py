"""Stage 8b — where do the full-length re-dock poses actually bind?

A better score is only meaningful if the ligand still occupies the canonical
divalent-cation vestibule. For every re-docked pose we therefore report:
  * distance from the pose centroid to the original grid-box centre
  * distance from the pose to the deleted loop (residues 224-296)
  * contacts (<= 3.5 A) with the canonical pore residues

Output: results/docking_full/pose_localisation.csv
"""
import os
import numpy as np
import pandas as pd
from openmm.app import PDBFile
from openmm import unit

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(RES, "docking_full")
POSES = os.path.join(OUT, "poses")

CENTER_NM = np.array([-5.48, -0.97, 8.32]) / 10.0
PORE_RESIDUES = {310: "Cys310", 311: "Asp311", 314: "His314",
                 347: "His347", 351: "Asp351", 410: "Asp410", 414: "Glu414"}


def receptor_frames():
    af = PDBFile(os.path.join(RES, "option_a", "SLC39A8_Q9C0K1_AF.pdb"))
    xyz = np.array(af.positions.value_in_unit(unit.nanometer))
    idx_pore, idx_loop = [], []
    for a in af.topology.atoms():
        rid = int(a.residue.id)
        if a.element.symbol == "H":
            continue
        if rid in PORE_RESIDUES:
            idx_pore.append(a.index)
        if 224 <= rid <= 296:
            idx_loop.append(a.index)
    return xyz, np.array(idx_pore), np.array(idx_loop), af


def read_pose_first_model(path):
    coords = []
    started = False
    for line in open(path):
        if line.startswith("MODEL"):
            if started:
                break
            started = True
            continue
        if line.startswith(("ATOM", "HETATM")) and started:
            coords.append([float(line[30:38]) / 10.0,
                           float(line[38:46]) / 10.0,
                           float(line[46:54]) / 10.0])
        elif line.startswith("ENDMDL"):
            break
    return np.array(coords)


def main():
    xyz, idx_pore, idx_loop, af = receptor_frames()
    rows = []
    for f in sorted(os.listdir(POSES)):
        if not f.endswith("_out.pdbqt"):
            continue
        name = f[:-len("_out.pdbqt")]
        pose = read_pose_first_model(os.path.join(POSES, f))
        if len(pose) == 0:
            continue
        cen = pose.mean(0)
        d_center = float(np.linalg.norm(cen - CENTER_NM))
        d_loop = float(np.linalg.norm(pose[:, None, :] - xyz[idx_loop][None, :, :], axis=2).min())
        contacts = []
        for rid, label in PORE_RESIDUES.items():
            sel = np.array([a.index for a in af.topology.atoms()
                            if int(a.residue.id) == rid and a.element.symbol != "H"])
            dmin = float(np.linalg.norm(pose[:, None, :] - xyz[sel][None, :, :], axis=2).min())
            if dmin <= 0.35:
                contacts.append(label)
        rows.append({
            "Name": name,
            "pose_centroid_dist_to_boxcentre_nm": round(d_center, 3),
            "min_dist_to_loop_nm": round(d_loop, 3),
            "n_pore_residue_contacts": len(contacts),
            "pore_contacts": ";".join(contacts),
        })
    df = pd.DataFrame(rows).sort_values("n_pore_residue_contacts", ascending=False)
    df.to_csv(os.path.join(OUT, "pose_localisation.csv"), index=False)
    print(df.to_string(index=False))
    print("\n=== summary ===")
    print(f"poses within 1.0 nm of box centre : {(df['pose_centroid_dist_to_boxcentre_nm'] < 1.0).sum()}/{len(df)}")
    print(f"poses with >= 2 pore contacts     : {(df['n_pore_residue_contacts'] >= 2).sum()}/{len(df)}")
    print(f"poses with >= 3 pore contacts     : {(df['n_pore_residue_contacts'] >= 3).sum()}/{len(df)}")
    print(f"median distance to loop           : {df['min_dist_to_loop_nm'].median():.3f} nm")


if __name__ == "__main__":
    main()
