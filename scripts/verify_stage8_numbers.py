"""Numeric audit for the stage-8 full-length re-docking integration."""
import os
import sys
import numpy as np
import pandas as pd
from openmm.app import PDBFile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
MD = os.path.join(ROOT, "Manuscript_OptionA_RA_secondary_KOA_NFIC_SLC39A8.md")
SUPP = os.path.join(ROOT, "supplementary_materials", "Supplementary_Information_OptionA_RA_KOA.md")

hay = open(MD, encoding="utf-8").read() + "\n" + open(SUPP, encoding="utf-8").read()
checks = []


def chk(label, expected, actual, tol=5e-3):
    ok = abs(float(actual) - float(expected)) <= tol
    checks.append((label, expected, actual, ok))


# --- pLDDT -------------------------------------------------------------------
af = PDBFile(os.path.join(RES, "option_a", "SLC39A8_Q9C0K1_AF.pdb"))
pl = {}
for line in open(os.path.join(RES, "option_a", "SLC39A8_Q9C0K1_AF.pdb")):
    if line.startswith("ATOM") and line[12:16].strip() == "CA":
        pl[int(line[22:26])] = float(line[60:66])
loop = [pl[i] for i in range(224, 297)]
core = [pl[i] for i in range(126, 461) if not 224 <= i <= 296]
chk("loop mean pLDDT", 34.6, np.mean(loop), 0.06)
chk("loop min pLDDT", 25.2, np.min(loop), 0.06)
chk("loop n<50", 67, sum(1 for v in loop if v < 50), 0)
chk("TM core mean pLDDT", 86.4, np.mean(core), 0.06)

# --- frame identity ----------------------------------------------------------
a = PDBFile(os.path.join(RES, "docking", "SLC39A8_TM_core.pdb"))
from openmm import unit
from stage7_md_analysis import kabsch_fit  # noqa
A, B = [], []
afca = {int(at.residue.id): np.array(p.value_in_unit(unit.nanometer))
        for at, p in zip(af.topology.atoms(), af.positions) if at.name == "CA"}
for at, p in zip(a.topology.atoms(), a.positions):
    if at.name == "CA":
        A.append(np.array(p.value_in_unit(unit.nanometer)))
        B.append(afca[int(at.residue.id)])
dmax = float(np.abs(np.array(A) - np.array(B)).max())
checks.append(("max CA deviation trimmed vs full (nm)", 0.0, dmax, dmax < 1e-6))

# --- re-dock statistics ------------------------------------------------------
s = pd.read_csv(os.path.join(RES, "docking_full", "redock_scores.csv"))
l = pd.read_csv(os.path.join(RES, "docking_full", "pose_localisation.csv"))
for d in (s, l):
    d["Key"] = d["Name"].astype(str).str.lower().str.replace(r"[^a-z0-9]", "", regex=True)
m = s.merge(l.drop(columns=["Name"]), on="Key", how="left")
chk("n compounds docked", 42, len(m), 0)
chk("median score shift", -0.473, m["delta_kcal"].median(), 0.005)
chk("n improved >0.5", 20, (m["delta_kcal"] < -0.5).sum(), 0)
chk("n worsened >0.5", 4, (m["delta_kcal"] > 0.5).sum(), 0)
chk("poses >=2 pore contacts", 41, (m["n_pore_residue_contacts"] >= 2).sum(), 0)
chk("poses >=3 pore contacts", 31, (m["n_pore_residue_contacts"] >= 3).sum(), 0)
chk("poses within 1 nm of centre", 33, (m["pose_centroid_dist_to_boxcentre_nm"] < 1.0).sum(), 0)
chk("median lig-loop distance", 0.307, m["min_dist_to_loop_nm"].median(), 0.005)


def _key(name):
    import re
    return re.sub(r"[^a-z0-9]", "", name.lower())


def val(name, col):
    rows = m[m["Key"] == _key(name)]
    return float(rows[col].iloc[0])


for nm, exp in [("Tasquinimod", -8.229), ("Baicalein", -8.383), ("Sulfasalazine", -8.184),
                ("Meloxicam", -7.995), ("Paquinimod", -7.950), ("Tanshinone_IIA", -8.650),
                ("Epigallocatechin_gallate", -7.598)]:
    chk(f"Vina_full {nm}", exp, val(nm, "Vina_full"), 6e-3)
for nm, exp in [("Celastrol", 2.546), ("Celecoxib", 0.743),
                ("Deferasirox", 0.388), ("Methotrexate", 0.028)]:
    chk(f"delta {nm}", exp, val(nm, "delta_kcal"), 6e-3)

# --- text presence -----------------------------------------------------------
for s_, lab in [("Tanshinone IIA", "Tanshinone IIA cited"),
                ("Table S24", "Table S24 cited"),
                ("Figure S5", "Figure S5 cited"),
                ("0.307", "lig-loop median cited"),
                ("−0.473", "median shift cited")]:
    checks.append((lab, "present", "present" if s_ in hay else "MISSING", s_ in hay))

print(f"{'CHECK':44s} {'EXPECTED':>12s} {'ACTUAL':>14s}  OK")
print("-" * 88)
bad = 0
for label, exp, act, ok in checks:
    e = f"{exp:.4g}" if isinstance(exp, (int, float)) else str(exp)
    a_ = f"{act:.4g}" if isinstance(act, (int, float)) and not isinstance(act, bool) else str(act)
    print(f"{label:44s} {e:>12s} {a_:>14s}  {'v' if ok else 'X'}")
    bad += 0 if ok else 1
print("-" * 88)
print(f"{len(checks)-bad}/{len(checks)} passed")
sys.exit(1 if bad else 0)
