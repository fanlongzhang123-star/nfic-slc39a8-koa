"""Stage 7h — ligand-receptor MM interaction energy along the trajectories.

This is an *MM* interaction energy (Coulomb + Lennard-Jones between the ligand and
the protein, using the simulation force-field parameters), not MM/PBSA: no
Poisson-Boltzmann solver or AmberTools is available on this machine, so no
implicit-solvent term is invented.

Every pair distance is folded with the minimum-image convention using the per-frame
box lengths; without that, wrapped ligand images give nonsense energies.

Outputs: results/md/analysis/<system>/mm_energy.csv + mm_energy_summary.csv
"""
import os
import sys
import json
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stage7_md_analysis import read_dcd, load_meta, parse_topology

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(ROOT, "results", "md")
OUTROOT = os.path.join(MD, "analysis")

COULOMB_K = 138.935456  # kJ nm / (mol e^2)
SYSTEMS = ["TasquinimodFL", "MeloxicamFL", "DeferasiroxFL"]


def analyse(name, stride=20):
    d, atoms, lig = load_meta(name)
    if not lig:
        raise SystemExit(f"{name} has no ligand")
    from openmm import XmlSerializer, unit
    system = XmlSerializer.deserialize(open(os.path.join(d, "system.xml")).read())
    nb = next(f for f in system.getForces() if f.__class__.__name__ == "NonbondedForce")

    q = np.empty(system.getNumParticles())
    sig = np.empty(system.getNumParticles())
    eps = np.empty(system.getNumParticles())
    for i in range(system.getNumParticles()):
        c, s, e = nb.getParticleParameters(i)
        q[i] = c.value_in_unit(unit.elementary_charge)
        sig[i] = s.value_in_unit(unit.nanometer)
        eps[i] = e.value_in_unit(unit.kilojoule_per_mole)

    off = lig["ligand_offset"]
    lig_ids = np.arange(off, system.getNumParticles())
    from openmm.app import PDBFile
    _AA = set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL HID HIE HIP CYX ASH GLH LYN'.split())
    _top = PDBFile(os.path.join(d, 'topology.pdb')).topology
    prot = np.array([a.index for a in _top.atoms() if a.residue.name in _AA], dtype=int)
    assert prot.max() < off, 'protein must precede the ligand block'

    traj, cells = read_dcd(os.path.join(d, "production.dcd"), stride=stride, return_cells=True)
    n = traj.shape[0]
    rows = []
    for i in range(n):
        fr = traj[i]
        L = np.array([cells[i][0], cells[i][1], cells[i][2]])
        dxyz = fr[prot][None, :, :] - fr[lig_ids][:, None, :]      # (n_lig, n_prot, 3)
        dxyz -= np.round(dxyz / L) * L                              # minimum image
        r = np.sqrt((dxyz ** 2).sum(2))
        np.clip(r, 0.05, None, out=r)
        s6 = (0.5 * (sig[prot][None, :] + sig[lig_ids][:, None]) / r) ** 6
        lj = 4 * np.sqrt(eps[prot][None, :] * eps[lig_ids][:, None]) * (s6 ** 2 - s6)
        coul = COULOMB_K * q[prot][None, :] * q[lig_ids][:, None] / r
        rows.append({"frame": i, "time_ns": i * 10.0 * stride / 1000.0,
                     "e_mm_kjmol": float(lj.sum() + coul.sum()),
                     "e_lj_kjmol": float(lj.sum()),
                     "e_coul_kjmol": float(coul.sum())})
    df = pd.DataFrame(rows)
    odir = os.path.join(OUTROOT, name)
    os.makedirs(odir, exist_ok=True)
    df.to_csv(os.path.join(odir, "mm_energy.csv"), index=False)

    # equilibrated portion only (drop the first 10%)
    eq = df[df.time_ns >= 2.0]
    print(f"[{name}] {len(df)} frames | mean MM = {eq.e_mm_kjmol.mean():.1f} kJ/mol "
          f"(LJ {eq.e_lj_kjmol.mean():.1f} + Coul {eq.e_coul_kjmol.mean():.1f}), "
          f"sd {eq.e_mm_kjmol.std():.1f}")
    return {"ligand": name.replace("FL", ""),
            "n_frames": len(df),
            "e_mm_mean_kjmol": round(float(eq.e_mm_kjmol.mean()), 1),
            "e_mm_sd_kjmol": round(float(eq.e_mm_kjmol.std()), 1),
            "e_lj_mean_kjmol": round(float(eq.e_lj_kjmol.mean()), 1),
            "e_coul_mean_kjmol": round(float(eq.e_coul_kjmol.mean()), 1)}


if __name__ == "__main__":
    summary = [analyse(n) for n in SYSTEMS]
    df = pd.DataFrame(summary)
    df.to_csv(os.path.join(OUTROOT, "mm_energy_summary.csv"), index=False)
    print(df.to_string(index=False))
