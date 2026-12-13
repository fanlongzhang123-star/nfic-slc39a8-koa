# -*- coding: utf-8 -*-
"""Ligand displacement from the pore centre over time (minimum image per frame)."""
import os
import numpy as np
import pandas as pd
import MDAnalysis as mda

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(ROOT, "results", "md")
PORE = "resid 310 311 314 347 351 410 414"
rows = []

for s in ["TasquinimodFL", "MeloxicamFL", "DeferasiroxFL"]:
    d = os.path.join(MD, "systems", s)
    u = mda.Universe(os.path.join(d, "topology.pdb"), os.path.join(d, "production.dcd"))
    pore = u.select_atoms(f"protein and {PORE}")
    ca = u.select_atoms(f"protein and {PORE} and name CA")
    lig = u.select_atoms("resname LIG")
    prot = u.select_atoms("protein")
    out = []
    for i in range(0, len(u.trajectory), 20):
        u.trajectory[i]
        L = u.dimensions[:3]
        pcom = prot.center_of_mass()
        lcom = lig.center_of_mass()
        d3 = lcom - pcom
        lcom = lcom - np.round(d3 / L) * L          # unwrap ligand to protein image
        pc = ca.center_of_mass()
        vec = lcom - pc
        vec = vec - np.round(vec / L) * L
        out.append(dict(t_ns=u.trajectory.time / 1000.0,
                        d_pore_nm=float(np.linalg.norm(vec) / 10.0),
                        dz_nm=float(abs(vec[2]) / 10.0),
                        dxy_nm=float(np.linalg.norm(vec[:2]) / 10.0)))
    df = pd.DataFrame(out)
    df.insert(0, "ligand", s.replace("FL", ""))
    rows.append(df)
    print(f"{s:16s} d_pore mean={df.d_pore_nm.mean():.2f} nm  first5={df.d_pore_nm.head().mean():.2f}  last5={df.d_pore_nm.tail().mean():.2f}  max={df.d_pore_nm.max():.2f}")

all_df = pd.concat(rows, ignore_index=True)
p = os.path.join(MD, "analysis", "ligand_pore_distance.csv")
all_df.to_csv(p, index=False)
print("saved", p)
