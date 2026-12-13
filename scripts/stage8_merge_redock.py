"""Stage 8 (post-processing) — merge full-length re-dock scores with the original trimmed-receptor screen.

Reads the Vina poses already written to results/docking_full/poses/ so the docking
itself is not repeated.

Output: results/docking_full/redock_scores.csv
"""
import os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(RES, "docking_full")
POSES = os.path.join(OUT, "poses")


def best_affinity(out_pdbqt):
    """Best affinity from the REMARK VINA RESULT lines of a Vina output file."""
    vals = []
    for line in open(out_pdbqt):
        if line.startswith("REMARK VINA RESULT"):
            try:
                vals.append(float(line.split()[3]))
            except (IndexError, ValueError):
                pass
    return min(vals) if vals else np.nan


rows = []
for f in sorted(os.listdir(POSES)):
    if not f.endswith("_out.pdbqt"):
        continue
    name = f[:-len("_out.pdbqt")]
    rows.append({"SafeName": name, "Vina_full": best_affinity(os.path.join(POSES, f))})

full = pd.DataFrame(rows)
trim = pd.read_csv(os.path.join(RES, "docking", "slc39a8_vina_screening_results.csv"))
trim = trim[["Name", "SafeName", "Category", "Vina_Affinity_kcal", "QED",
             "Ligand_Efficiency", "Lipinski_Viol"]].rename(
    columns={"Vina_Affinity_kcal": "Vina_trimmed", "Ligand_Efficiency": "LE"})

m = full.merge(trim, on="SafeName", how="left")
m["delta_kcal"] = m["Vina_full"] - m["Vina_trimmed"]
m = m.sort_values("Vina_full")
m.to_csv(os.path.join(OUT, "redock_scores.csv"), index=False)

print(f"n docked: {m['Vina_full'].notna().sum()} / {len(m)}")
print(f"median shift (full - trimmed): {m['delta_kcal'].median():+.3f} kcal/mol")
print(f"mean   shift               : {m['delta_kcal'].mean():+.3f} kcal/mol")
print(f"n worsened > 0.5 kcal/mol  : {(m['delta_kcal'] > 0.5).sum()}")
print(f"n improved > 0.5 kcal/mol  : {(m['delta_kcal'] < -0.5).sum()}")
print("\n=== top 12 on the full-length receptor ===")
print(m.head(12)[["Name", "Vina_trimmed", "Vina_full", "delta_kcal", "QED"]].to_string(index=False))
print("\n=== the five Pareto-window candidates ===")
pareto = ["Tasquinimod", "Celecoxib", "Meloxicam", "Paquinimod", "Upadacitinib",
          "Deferasirox", "Sulfasalazine", "Methotrexate", "EGCG", "Celastrol"]
sub = m[m["Name"].isin(pareto)].sort_values("Vina_full")
print(sub[["Name", "Vina_trimmed", "Vina_full", "delta_kcal", "QED", "LE"]].to_string(index=False))
