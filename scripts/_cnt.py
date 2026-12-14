
import sys, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
d1 = pd.read_csv("results/md/analysis/ligand_pore_distance.csv")
d2 = pd.read_csv("results/md/analysis/ligand_pore_distance_replica.csv")
occ = pd.read_csv("results/md/analysis/contact_occupancy_statistics.csv")
print("R1 rows per ligand:", d1.groupby("ligand").size().to_dict())
print("R2 rows per ligand:", d2.groupby("ligand").size().to_dict())
print("R1 dt:", d1[d1.ligand=="Tasquinimod"].t_ns.diff().median())
print("occ frames_total:", occ.frames_total.unique())
