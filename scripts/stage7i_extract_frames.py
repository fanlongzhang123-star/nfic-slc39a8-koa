# -*- coding: utf-8 -*-
"""Extract 0/10/20 ns frames (protein + ligand) for the three ligand systems.

The DCD stores wrapped coordinates, so the ligand is pulled back to the protein
with the minimum-image convention before writing; otherwise the snapshots show a
"dissociated" ligand that is really an adjacent periodic image.
"""
import os
import numpy as np
import MDAnalysis as mda

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(ROOT, "results", "md")
OUT = os.path.join(MD, "frames")
os.makedirs(OUT, exist_ok=True)

SEL = "protein or resname LIG"
FRAMES = {"t00": 0, "t10": 1000, "t20": 1999}
SYSTEMS = ["TasquinimodFL", "MeloxicamFL", "DeferasiroxFL"]

for s in SYSTEMS:
    d = os.path.join(MD, "systems", s)
    u = mda.Universe(os.path.join(d, "topology.pdb"), os.path.join(d, "production.dcd"))
    prot = u.select_atoms("protein")
    lig = u.select_atoms("resname LIG")
    for tag, idx in FRAMES.items():
        u.trajectory[idx]
        # minimum-image unwrap of the ligand relative to the protein centroid
        L = u.dimensions[:3]
        pcom = prot.center_of_mass()
        shift = -np.round((lig.center_of_mass() - pcom) / L) * L
        lig.positions += shift
        p = os.path.join(OUT, f"{s}_{tag}.pdb")
        with mda.Writer(p, len(prot.atoms) + len(lig.atoms)) as w:
            w.write(prot + lig)
        print(f"{s} {tag} frame {idx} time {u.trajectory.time/1000:.2f} ns shift={np.round(shift,1)} -> {os.path.basename(p)}")

print("done")

