"""Stage 7c — turn the full-length Vina poses into fully protonated OpenFF ligands.

The stage-8 re-dock poses live in `results/docking_full/poses/*_out.pdbqt`, which
carry AutoDock atom types and only polar hydrogens. Parametrisation needs an
explicit-hydrogen molecule in the SDF atom order, so we

  1. convert model 1 to SDF with OpenBabel (bond perception + real elements),
  2. graph-match the heavy-atom skeleton onto the archived library SDF,
  3. transplant the pose coordinates, add hydrogens, relax them, and re-pin the
     heavy atoms to the docked positions.

Outputs: results/md/ligands_full/<name>_pose.sdf (+ summary json)
"""
import os
import json
import subprocess
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(RES, "md", "ligands_full")
POSES = os.path.join(RES, "docking_full", "poses")
LIB = os.path.join(RES, "docking", "ligands")
os.makedirs(OUT, exist_ok=True)

TARGETS = {"Tasquinimod": "Tasquinimod",
           "Meloxicam": "Meloxicam",
           "Deferasirox": "Deferasirox"}


def pdbqt_to_sdf(name):
    src = os.path.join(POSES, f"{name}_out.pdbqt")
    dst = os.path.join(OUT, f"{name}_vina.sdf")
    subprocess.run(["obabel", src, "-osdf", "-O", dst, "-f", "1", "-l", "1"],
                   check=True, capture_output=True)
    return dst


def map_pose_to_library(mol_lib, mol_pose):
    res = rdFMCS.FindMCS(
        [mol_lib, mol_pose],
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareAny,
        ringMatchesRingOnly=False, completeRingsOnly=False, timeout=30)
    if res.numAtoms != mol_lib.GetNumAtoms() or res.numAtoms != mol_pose.GetNumAtoms():
        raise RuntimeError(f"MCS covers {res.numAtoms}; library {mol_lib.GetNumAtoms()}, "
                           f"pose {mol_pose.GetNumAtoms()}")
    core = Chem.MolFromSmarts(res.smartsString)
    m_lib = mol_lib.GetSubstructMatch(core)
    m_pose = mol_pose.GetSubstructMatch(core)
    conf = mol_pose.GetConformer()
    coords = np.zeros((mol_lib.GetNumAtoms(), 3))
    for a_lib, a_pose in zip(m_lib, m_pose):
        coords[a_lib] = list(conf.GetAtomPosition(a_pose))
    return coords


def build(name):
    sdf_pose = pdbqt_to_sdf(name)
    mol_pose = Chem.MolFromMolFile(sdf_pose, removeHs=False, sanitize=True)
    if mol_pose is None:
        raise RuntimeError(f"cannot read {sdf_pose}")
    mol_pose = Chem.RemoveHs(mol_pose)

    lib_path = os.path.join(LIB, f"{name}.sdf")
    mol_lib = Chem.MolFromMolFile(lib_path, removeHs=True, sanitize=True)
    if mol_lib is None:
        raise RuntimeError(f"cannot read {lib_path}")

    xyz = map_pose_to_library(mol_lib, mol_pose)

    mol_h = Chem.AddHs(mol_lib, addCoords=False)
    conf = Chem.Conformer(mol_h.GetNumAtoms())
    for i in range(mol_lib.GetNumAtoms()):
        conf.SetAtomPosition(i, [float(v) for v in xyz[i]])
    for i in range(mol_lib.GetNumAtoms(), mol_h.GetNumAtoms()):
        conf.SetAtomPosition(i, [0.0, 0.0, 0.0])
    mol_h.RemoveAllConformers()
    mol_h.AddConformer(conf, assignId=True)
    AllChem.MMFFOptimizeMolecule(mol_h, maxIters=500, mmffVariant="MMFF94s")
    conf = mol_h.GetConformer()
    for i in range(mol_lib.GetNumAtoms()):
        conf.SetAtomPosition(i, [float(v) for v in xyz[i]])

    out_sdf = os.path.join(OUT, f"{name}_pose.sdf")
    w = Chem.SDWriter(out_sdf)
    w.write(mol_h)
    w.close()

    heavy = np.array([list(mol_h.GetConformer().GetAtomPosition(i))
                      for i in range(mol_h.GetNumAtoms())
                      if mol_h.GetAtomWithIdx(i).GetSymbol() != "H"])
    dev = float(np.abs(heavy - xyz).max())
    assert dev < 1e-3, f"{name}: heavy atoms drifted {dev:.4f} A"

    rec = {"ligand": name, "source": "docking_full/poses",
           "n_heavy": int(len(xyz)), "n_total_atoms": int(mol_h.GetNumAtoms()),
           "formal_charge": int(Chem.GetFormalCharge(mol_h)),
           "max_heavy_deviation_A": round(dev, 6),
           "centroid_A": np.round(np.array(xyz).mean(0), 3).tolist()}
    print(json.dumps(rec))
    return rec


if __name__ == "__main__":
    summary = [build(n) for n in TARGETS]
    json.dump(summary, open(os.path.join(OUT, "ligands_full.json"), "w"), indent=2)
