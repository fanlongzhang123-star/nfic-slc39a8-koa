# -*- coding: utf-8 -*-
"""Stage 7m — compare first runs and second replicas."""
import os
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(ROOT, "results", "md")
AN = os.path.join(MD, "analysis")

LIG = [("Tasquinimod", "TasquinimodFL"), ("Meloxicam", "MeloxicamFL"), ("Deferasirox", "DeferasiroxFL")]
rows = []
for lig, base in LIG:
    for run, suffix in (("R1", ""), ("R2", "_R2")):
        sysname = base + suffix
        d = pd.read_csv(os.path.join(AN, sysname, "ligand_retention.csv"))
        e = pd.read_csv(os.path.join(AN, sysname, "mm_energy.csv"))
        eq = e[e.time_ns >= 2.0]
        dist_path = os.path.join(AN, "ligand_pore_distance.csv" if run == "R1" else "ligand_pore_distance_replica.csv")
        dd = pd.read_csv(dist_path)
        dd = dd[dd.ligand == lig]
        rows.append({
            "ligand": lig, "run": run,
            "rmsd_mean_A": round(d.lig_rmsd_A.mean(), 2),
            "rmsd_max_A": round(d.lig_rmsd_A.max(), 2),
            "com_drift_mean_A": round(d.com_drift_A.mean(), 2),
            "contacts_mean": round(d.n_pore_contacts.mean(), 2),
            "pct_ge1": round((d.n_pore_contacts >= 1).mean() * 100, 1),
            "pct_ge2": round((d.n_pore_contacts >= 2).mean() * 100, 1),
            "final_contacts": d.pore_contacts.iloc[-1] if isinstance(d.pore_contacts.iloc[-1], str) else "none",
            "dist_mean_nm": round(dd.d_pore_nm.mean(), 2),
            "dist_first5_nm": round(dd.d_pore_nm.head(25).mean(), 2),
            "dist_last5_nm": round(dd.d_pore_nm.tail(25).mean(), 2),
            "mm_mean_kjmol": round(eq.e_mm_kjmol.mean(), 1),
            "mm_sd_kjmol": round(eq.e_mm_kjmol.std(), 1),
            "lj_mean_kjmol": round(eq.e_lj_kjmol.mean(), 1),
            "coul_mean_kjmol": round(eq.e_coul_kjmol.mean(), 1),
        })

df = pd.DataFrame(rows)
out = os.path.join(AN, "replica_comparison.csv")
df.to_csv(out, index=False)
pd.set_option("display.width", 220)
print(df.to_string(index=False))
print("saved", out)
