"""Stage 7 step 2b — turn docked poses into fully protonated OpenFF ligands.

The Vina/PLIP pose files retain heavy atoms plus a single polar hydrogen, while
the parametrisable molecule needs an explicit-hydrogen structure.  We therefore
rebuild each ligand from the archived SDF heavy-atom graph in *SDF atom order*
(the order Vina preserved), transplant the docked heavy-atom coordinates, and let
RDKit place the hydrogens (addCoords=True).  This keeps the docked conformation
exactly while producing a complete molecule for SMIRNOFF parametrisation.

Output: results/md/ligands/<name>_pose.pdb, <name>_pose.sdf, <name>.json
"""
import os
import json
import numpy as np

from rdkit import Chem
from rdkit.Chem import AllChem

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(RES, "md", "ligands")
os.makedirs(OUT, exist_ok=True)

PROBES = ["Tasquinimod", "Meloxicam", "Deferasirox"]


def plip_heavy_coords(name):
    """Heavy-atom coordinates (angstrom) from the PLIP pose, in file order."""
    path = os.path.join(RES, "docking", "plip", f"{name}_mode1.pdb")
    xyz, els = [], []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            el = line[76:78].strip()
            if el == "H":
                continue
            els.append(el)
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(xyz), els


def map_sdf_to_pose(mol_sdf, name):
    """Graph-match the SDF heavy-atom graph onto the PLIP pose atom order."""
    from rdkit.Chem import rdFMCS
    path = os.path.join(RES, "docking", "plip", f"{name}_mode1.pdb")
    block = "".join(l for l in open(path)
                    if l.startswith(("ATOM", "HETATM", "CONECT")))
    mol_pose = Chem.MolFromPDBBlock(block, removeHs=False, sanitize=False)
    if mol_pose is None:
        raise RuntimeError(f"cannot parse PLIP pose for {name}")
    # Explicitly drop hydrogens: proximity bonding may leave the single polar H
    # unbonded, in which case RDKit's removeHs leaves it in place.
    rw = Chem.RWMol(mol_pose)
    for idx in sorted([a.GetIdx() for a in rw.GetAtoms() if a.GetSymbol() == "H"], reverse=True):
        rw.RemoveAtom(idx)
    mol_pose = rw.GetMol()
    Chem.SanitizeMol(mol_pose, Chem.SANITIZE_ALL ^ Chem.SANITIZE_PROPERTIES)

    res = rdFMCS.FindMCS(
        [mol_sdf, mol_pose],
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareAny,
        ringMatchesRingOnly=False,
        completeRingsOnly=False,
        timeout=30,
    )
    core = Chem.MolFromSmarts(res.smartsString)
    if res.numAtoms != mol_sdf.GetNumAtoms() or res.numAtoms != mol_pose.GetNumAtoms():
        raise RuntimeError(
            f"{name}: MCS covers {res.numAtoms} atoms but molecules have "
            f"{mol_sdf.GetNumAtoms()} (SDF) / {mol_pose.GetNumAtoms()} (pose)")
    m_sdf = mol_sdf.GetSubstructMatch(core)
    m_pose = mol_pose.GetSubstructMatch(core)
    assert len(m_sdf) == mol_sdf.GetNumAtoms(), f"{name}: incomplete SDF mapping"
    conf = mol_pose.GetConformer()
    coords = np.zeros((mol_sdf.GetNumAtoms(), 3))
    for a_sdf, a_pose in zip(m_sdf, m_pose):
        coords[a_sdf] = list(conf.GetAtomPosition(a_pose))
    return coords


def build_pose_mol(name):
    sdf_path = os.path.join(RES, "docking", "ligands", f"{name}.sdf")
    mol = Chem.MolFromMolFile(sdf_path, removeHs=True, sanitize=True)
    if mol is None:
        raise RuntimeError(f"cannot parse {sdf_path}")

    xyz = map_sdf_to_pose(mol, name)
    mol_h = Chem.AddHs(mol, addCoords=False)
    conf = Chem.Conformer(mol_h.GetNumAtoms())
    for i in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(i, [float(x) for x in xyz[i]])
    for i in range(mol.GetNumAtoms(), mol_h.GetNumAtoms()):
        conf.SetAtomPosition(i, [0.0, 0.0, 0.0])
    mol_h.RemoveAllConformers()
    mol_h.AddConformer(conf, assignId=True)
    AllChem.MMFFOptimizeMolecule(mol_h, maxIters=500, mmffVariant="MMFF94s")
    conf = mol_h.GetConformer()
    for i in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(i, [float(x) for x in xyz[i]])

    return mol, mol_h, xyz, [a.GetSymbol() for a in mol.GetAtoms()]


def main():
    summary = []
    for name in PROBES:
        heavy, mol_h, xyz, els = build_pose_mol(name)
        sdf_out = os.path.join(OUT, f"{name}_pose.sdf")
        pdb_out = os.path.join(OUT, f"{name}_pose.pdb")
        w = Chem.SDWriter(sdf_out)
        w.write(mol_h)
        w.close()
        Chem.MolToPDBFile(mol_h, pdb_out)

        heavy_pos = np.array([list(mol_h.GetConformer().GetAtomPosition(i))
                              for i in range(mol_h.GetNumAtoms()) if
                              mol_h.GetAtomWithIdx(i).GetSymbol() != "H"])
        dev = np.abs(heavy_pos - xyz).max()
        assert dev < 1e-3, f"{name}: heavy atoms drifted {dev:.4f} A from docked pose"

        rec = {
            "ligand": name,
            "n_heavy": int(mol_h.GetNumAtoms() - sum(1 for a in mol_h.GetAtoms() if a.GetSymbol() == "H")),
            "n_total_atoms": int(mol_h.GetNumAtoms()),
            "formal_charge": int(Chem.GetFormalCharge(mol_h)),
            "max_heavy_deviation_from_pose_A": round(float(dev), 6),
            "smiles": Chem.MolToSmiles(mol_h),
        }
        summary.append(rec)
        print(json.dumps(rec, indent=2))

    json.dump(summary, open(os.path.join(OUT, "ligands_pose.json"), "w"), indent=2)


if __name__ == "__main__":
    main()
