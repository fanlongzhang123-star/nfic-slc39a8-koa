"""Stage 7f — ligand retention analysis for a full-length membrane trajectory.

Per the project decision, ligand RMSD is referenced to the **minimised/equilibrated
pose** (the production trajectory's first frame), not to the rigid docked pose.

Reports per frame:
  * ligand heavy-atom RMSD after superposing the TM scaffold
  * ligand centre-of-mass drift
  * number of canonical pore residues within 3.5 A of any ligand heavy atom
"""
import os
import sys
import json
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stage7_md_analysis import read_dcd, load_meta, kabsch_fit, parse_topology

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(ROOT, "results", "md")
OUTROOT = os.path.join(MD, "analysis")

TM_FIT = np.arange(296, 460)          # ordinals: TM scaffold 297-460 Cα
PORE_IDS = {310: "CYS", 311: "ASP", 314: "HIS", 347: "HIS",
            351: "ASP", 410: "ASP", 414: "GLU"}


def analyse(name, stride=2):
    d, atoms, lig = load_meta(name)
    if not lig:
        raise SystemExit(f"{name} has no ligand")
    top = parse_topology(os.path.join(d, "topology.pdb"))
    ca_idx = np.array(atoms["CA_indices"])
    off = lig["ligand_offset"]
    heavy = np.array(lig["heavy_atom_indices"]) + off

    traj, cells = read_dcd(os.path.join(d, "production.dcd"), stride=stride, return_cells=True)
    n = traj.shape[0]
    times = np.arange(n) * 10.0 * stride / 1000.0
    print(f"[{name}] {n} frames ~ {times[-1]:.2f} ns, ligand heavy atoms={len(heavy)}")

    # The DCD stores each molecule wrapped into the primary cell, so the ligand
    # block can sit in a neighbouring image of the protein. Fold it back with the
    # minimum-image convention before any distance is computed.
    for i in range(n):
        c = cells[i]
        L = np.array([c[0], c[1], c[2]]) if c is not None else None
        if L is None:
            continue
        dvec = traj[i][heavy].mean(0) - traj[i][ca_idx].mean(0)
        shift = np.round(dvec / L) * L
        traj[i][heavy] -= shift

    # canonical pore residues (heavy atoms only)
    pore_atoms = {}
    for rid, rn in PORE_IDS.items():
        sel = [i for i in range(top["resid"].shape[0])
               if top["resid"][i] == rid and top["resname"][i] == rn and top["element"][i] != "H"]
        if sel:
            pore_atoms[rn + str(rid)] = np.array(sel)

    ref = traj[0]
    ref_ca = ref[ca_idx]
    ref_heavy = ref[heavy]
    rows = []
    for i in range(n):
        fr = traj[i]
        R, t = kabsch_fit(fr[ca_idx][TM_FIT], ref_ca[TM_FIT])
        lig_now = fr[heavy] @ R.T + t
        rmsd = float(np.sqrt(((lig_now - ref_heavy) ** 2).sum(1).mean()))
        # COM drift must be measured in the *aligned* frame: the raw ligand block can
        # be wrapped into a neighbouring cell, and comparing raw coordinates gives
        # spurious 60+ A jumps on the frames that straddle the boundary.
        com = float(np.linalg.norm(lig_now.mean(0) - ref_heavy.mean(0)))
        hits = []
        for label, sel in pore_atoms.items():
            if np.linalg.norm(lig_now[:, None, :] - (fr[sel] @ R.T + t)[None, :, :], axis=2).min() <= 0.35:
                hits.append(label)
        rows.append({"frame": i, "time_ns": times[i], "lig_rmsd_A": rmsd * 10,
                     "com_drift_A": com * 10, "n_pore_contacts": len(hits),
                     "pore_contacts": ";".join(hits)})
    df = pd.DataFrame(rows)
    odir = os.path.join(OUTROOT, name)
    os.makedirs(odir, exist_ok=True)
    df.to_csv(os.path.join(odir, "ligand_retention.csv"), index=False)

    print(f"  RMSD to equilibrated pose : mean {df.lig_rmsd_A.mean():.2f} A, "
          f"max {df.lig_rmsd_A.max():.2f} A, final {df.lig_rmsd_A.iloc[-1]:.2f} A")
    print(f"  COM drift                 : mean {df.com_drift_A.mean():.2f} A, max {df.com_drift_A.max():.2f} A")
    print(f"  pore contacts             : mean {df.n_pore_contacts.mean():.2f}, "
          f"min {df.n_pore_contacts.min()}, final {df.n_pore_contacts.iloc[-1]}")
    print(f"  frames with >=1 contact    : {(df.n_pore_contacts >= 1).mean()*100:.0f}%")
    print(f"  frames with >=2 contacts   : {(df.n_pore_contacts >= 2).mean()*100:.0f}%")
    print(f"  final contacts            : {df.pore_contacts.iloc[-1]}")
    return df


if __name__ == "__main__":
    ap_args = sys.argv[1:] or ["TasquinimodFL"]
    for nm in ap_args:
        analyse(nm)
