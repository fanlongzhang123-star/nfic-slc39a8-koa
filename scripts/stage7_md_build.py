"""Stage 7 step 2 — build explicit POPC membrane systems for SLC39A8.

Systems (Enhancement Plan section 3.2):
  1 Apo            no ligand (open-pore baseline)
  2 Tasquinimod    Vina rank #1 (-7.658 kcal/mol, QED 0.722)
  3 Meloxicam      highest QED/LE among top hits (0.861 / 0.328)
  4 Deferasirox    deep-pore control with a strict static H-bond

Design
------
`Modeller.addMembrane()` re-orients and re-solvates the solute, so a docked
ligand must travel through the *same* transform.  We therefore hand the ligand
to the membrane builder as an inert placeholder residue, let OpenMM place the
membrane, then strip the placeholder, build the protein/lipid/water System with
AMBER ff14SB + lipid17, and finally splice in an OpenFF Sage (SMIRNOFF) ligand
System at the transformed coordinates.  Splitting avoids ever asking the AMBER
force field to type a small molecule.

Outputs: results/md/systems/<name>/{system.xml, topology.pdb, positions.npy, build.json}
"""
import os
import json
import time
import pickle
import argparse
import numpy as np

from openmm import unit, XmlSerializer, Vec3
from openmm.app import PDBFile, Modeller, ForceField, PME, HBonds

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
MDROOT = os.path.join(RES, "md")
SYSROOT = os.path.join(MDROOT, "systems")
LIGDIR = os.path.join(MDROOT, "ligands")
os.makedirs(SYSROOT, exist_ok=True)

RECEPTOR = os.path.join(MDROOT, "receptor_prepared.pdb")
FF_FILES = ["amber14-all.xml", "amber14/tip3p.xml"]
PADDING_NM = 0.9
IONIC_M = 0.15

SYSTEMS = {
    "ApoFL": None,
    "Apo": None,
    "Tasquinimod": "Tasquinimod",
    "Meloxicam": "Meloxicam",
    "Deferasirox": "Deferasirox",
}

RECEPTORS = {"ApoFL": "receptor_full_prepared.pdb"}


# ---------------------------------------------------------------------------
def placeholder_ligand_pdb(name):
    """Re-emit the posed ligand as a single inert residue (chain Z, resname LIG)."""
    src = os.path.join(LIGDIR, f"{name}_pose.pdb")
    out = os.path.join(LIGDIR, f"{name}_placeholder.pdb")
    lines = []
    serial = 1
    for line in open(src):
        if line.startswith(("ATOM", "HETATM")):
            el = line[76:78].strip() or line[12:16].strip()[0]
            lines.append(
                f"HETATM{serial:5d} {line[12:16]:4s} LIG Z   1    "
                f"{line[30:38]}{line[38:46]}{line[46:54]}  1.00  0.00          {el:>2s}\n")
            serial += 1
    lines.append("TER\nEND\n")
    open(out, "w").writelines(lines)
    return out


def ribbon(name):
    return {"Tasquinimod": 2, "Meloxicam": 3, "Deferasirox": 4}[name]


def kabsch(P, Q):
    """Rotation R and translation t such that  P @ R.T + t  best fits  Q."""
    Pc, Qc = P.mean(0), Q.mean(0)
    H = (P - Pc).T @ (Q - Qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = Qc - R @ Pc
    return R, t


def build(name, padding_nm=PADDING_NM, ionic_M=IONIC_M):
    outdir = os.path.join(SYSROOT, name)
    os.makedirs(outdir, exist_ok=True)
    t0 = time.time()
    ligand = SYSTEMS[name]

    rec = PDBFile(os.path.join(MDROOT, RECEPTORS.get(name, "receptor_prepared.pdb")))
    orig_xyz = np.array(rec.positions.value_in_unit(unit.nanometer))
    modeller = Modeller(rec.topology, rec.positions)
    n_prot_atoms = modeller.topology.getNumAtoms()

    ff = ForceField(*FF_FILES)
    print(f"[{name}] building POPC bilayer + 0.15 M NaCl ...")
    modeller.addMembrane(
        ff,
        lipidType="POPC",
        minimumPadding=padding_nm * unit.nanometer,
        ionicStrength=ionic_M * unit.molar,
        neutralize=True,
    )
    print(f"[{name}] membrane ok ({time.time()-t0:.1f}s) atoms={modeller.topology.getNumAtoms()}")

    pos = np.array(modeller.positions.value_in_unit(unit.nanometer))
    prot_names = [r.name for r in list(modeller.topology.residues())[:262]]
    assert prot_names == [r.name for r in rec.topology.residues()], \
        "addMembrane reordered the solute - cannot map ligand coordinates"

    # Rigid transform applied to the solute by the membrane builder
    R, t = kabsch(orig_xyz, pos[:n_prot_atoms])
    resid = np.abs((orig_xyz @ R.T + t) - pos[:n_prot_atoms]).max()
    print(f"[{name}] membrane transform recovered, max protein residual = {resid:.2e} nm")
    assert resid < 1e-4, "membrane transform is not a rigid body motion"

    lig_xyz = None
    if ligand:
        lig_raw = PDBFile(os.path.join(LIGDIR, f"{ligand}_pose.pdb"))
        lig_xyz = np.array(lig_raw.positions.value_in_unit(unit.nanometer)) @ R.T + t
        lig_names = [r.name for r in lig_raw.topology.residues()][0]

    # drop waters sitting in the ligand site
    if lig_xyz is not None:
        wat_to_del = []
        for r in modeller.topology.residues():
            if r.name in ("HOH", "WAT"):
                idx = [a.index for a in r.atoms()]
                d = np.linalg.norm(pos[idx][:, None, :] - lig_xyz[None, :, :], axis=2).min()
                if d < 0.16:  # 1.6 A
                    wat_to_del.append(r)
        if wat_to_del:
            print(f"[{name}] deleting {len(wat_to_del)} water molecules overlapping the ligand")
            modeller.delete(wat_to_del)
            pos = np.array(modeller.positions.value_in_unit(unit.nanometer))

    box = modeller.topology.getPeriodicBoxVectors()
    box_nm = np.array([[x for x in v.value_in_unit(unit.nanometer)] for v in box], dtype=float)

    system = ff.createSystem(
        modeller.topology,
        nonbondedMethod=PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=HBonds,
        rigidWater=True,
        ewaldErrorTolerance=1e-4,
        removeCMMotion=True,
    )
    system.setDefaultPeriodicBoxVectors(*box)

    positions = np.array(modeller.positions.value_in_unit(unit.nanometer))
    n_atoms_prot_sys = system.getNumParticles()
    assert n_atoms_prot_sys == positions.shape[0], "system/positions length mismatch"

    if ligand:
        system, positions = splice_ligand(name, system, positions, lig_xyz, outdir)

    nbf = next(f for f in system.getForces() if f.__class__.__name__ == "NonbondedForce")
    q = sum(nbf.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
            for i in range(system.getNumParticles()))

    with open(os.path.join(outdir, "system.xml"), "w") as f:
        f.write(XmlSerializer.serialize(system))
    # topology.pdb describes only protein+membrane (the ligand block is appended
    # at the end of the particle list and is described in ligand_splice.json)
    with open(os.path.join(outdir, "topology.pdb"), "w") as f:
        PDBFile.writeFile(modeller.topology, modeller.positions, f)
    ca_idx = [a.index for a in modeller.topology.atoms() if a.name == "CA"]
    json.dump({"n_atoms_membrane": int(n_atoms_prot_sys), "CA_indices": ca_idx},
              open(os.path.join(outdir, "atoms.json"), "w"))
    np.save(os.path.join(outdir, "positions.npy"), positions)

    meta = {
        "system": name,
        "ligand": ligand,
        "n_atoms": int(system.getNumParticles()),
        "n_atoms_protein_membrane": int(n_atoms_prot_sys),
        "n_ligand_atoms": int(system.getNumParticles() - n_atoms_prot_sys),
        "box_nm": np.round(box_nm, 3).tolist(),
        "volume_nm3": round(float(abs(np.linalg.det(box_nm))), 1),
        "net_charge_e": round(float(q), 3),
        "ionic_strength_M": ionic_M,
        "padding_nm": padding_nm,
        "build_seconds": round(time.time() - t0, 1),
        "forcefield": "amber14 ff14SB + lipid17 + tip3p; ligand = OpenFF Sage 2.1.0",
    }
    json.dump(meta, open(os.path.join(outdir, "build.json"), "w"), indent=2)
    print(json.dumps(meta, indent=2))
    return meta


def splice_ligand(name, system, positions, lig_xyz, outdir):
    """Append SMIRNOFF ligand particles and intramolecular forces to the AMBER System."""
    from openff.toolkit import Molecule as OFFMolecule, ForceField as OFFF
    from openmm import XmlSerializer as XS

    sdf = os.path.join(LIGDIR, f"{name}_pose.sdf")
    mol = OFFMolecule.from_file(sdf, allow_undefined_stereo=True)
    # AM1-BCC is unavailable (no AmberTools/OpenEye); use the OpenFF NAGL GNN
    # surrogate, which is trained to reproduce AM1-BCC charges.
    try:
        mol.assign_partial_charges("openff-gnn-am1bcc-1.0.0.pt")
        charge_src = "NAGL openff-gnn-am1bcc-1.0.0 (AM1-BCC surrogate)"
    except Exception as exc:  # pragma: no cover - fallback path
        print(f"[{name}] NAGL charges unavailable ({exc}); falling back to MMFF94")
        from rdkit import Chem
        rd = Chem.MolFromMolFile(sdf, removeHs=False)
        Chem.rdPartialCharges.ComputeGasteigerCharges(rd) if False else None
        raise
    off_ff = OFFF("openff-2.1.0.offxml")
    lig_sys = off_ff.create_openmm_system(
        mol.to_topology(), charge_from_molecules=[mol])

    offset = system.getNumParticles()
    n_lig = lig_sys.getNumParticles()
    assert n_lig == len(lig_xyz), f"ligand atom count mismatch {n_lig} vs {len(lig_xyz)}"

    allowed = {"NonbondedForce", "HarmonicBondForce", "HarmonicAngleForce",
               "PeriodicTorsionForce", "CMMotionRemover"}
    for force in lig_sys.getForces():
        nm = force.__class__.__name__
        if nm not in allowed:
            raise RuntimeError(f"unexpected ligand force type: {nm}")

    # particles: masses onto the System, LJ/charge onto the shared NonbondedForce
    tgt_nb = next(f for f in system.getForces() if f.__class__.__name__ == "NonbondedForce")
    src_nb = next(f for f in lig_sys.getForces() if f.__class__.__name__ == "NonbondedForce")
    for i in range(n_lig):
        system.addParticle(lig_sys.getParticleMass(i))
        charge, sigma, eps = src_nb.getParticleParameters(i)
        tgt_nb.addParticle(charge, sigma, eps)

    # 1-4 / 1-3 exceptions
    for k in range(src_nb.getNumExceptions()):
        i, j, qq, ss, ee = src_nb.getExceptionParameters(k)
        tgt_nb.addException(i + offset, j + offset, qq, ss, ee)

    def copy_force(cls_name, add_name):
        try:
            tgt = next(f for f in system.getForces() if f.__class__.__name__ == cls_name)
        except StopIteration:
            return None
        src = next(f for f in lig_sys.getForces() if f.__class__.__name__ == cls_name)
        return tgt, src

    # bonds / angles / torsions
    for cls in ("HarmonicBondForce", "HarmonicAngleForce", "PeriodicTorsionForce"):
        pair = copy_force(cls, None)
        if pair is None:
            continue
        tgt, src = pair
        if cls == "HarmonicBondForce":
            for k in range(src.getNumBonds()):
                a, b, r0, kb = src.getBondParameters(k)
                tgt.addBond(a + offset, b + offset, r0, kb)
        elif cls == "HarmonicAngleForce":
            for k in range(src.getNumAngles()):
                a, b, c, th0, ka = src.getAngleParameters(k)
                tgt.addAngle(a + offset, b + offset, c + offset, th0, ka)
        else:
            for k in range(src.getNumTorsions()):
                a, b, c, d, per, phase, kk = src.getTorsionParameters(k)
                tgt.addTorsion(a + offset, b + offset, c + offset, d + offset, per, phase, kk)

    # OpenFF already constrains every X-H bond; copy those constraints in so the
    # ligand stays consistent with the HBonds-constrained protein/lipid system.
    n_constraints = 0
    for k in range(lig_sys.getNumConstraints()):
        a, b, d = lig_sys.getConstraintParameters(k)
        system.addConstraint(a + offset, b + offset, d)
        n_constraints += 1
    print(f"[{name}] ligand spliced: {n_lig} atoms, {n_constraints} X-H constraints")

    new_positions = np.vstack([positions, lig_xyz])
    heavy = None
    from openff.toolkit import Molecule as _M
    _mol = _M.from_file(os.path.join(LIGDIR, f"{name}_pose.sdf"), allow_undefined_stereo=True)
    heavy = [i for i, a in enumerate(_mol.atoms) if a.symbol != "H"]
    meta = {
        "n_ligand_atoms": n_lig,
        "ligand_offset": offset,
        "xh_constraints": n_constraints,
        "heavy_atom_indices": heavy,
        "charge_model": "OpenFF NAGL openff-gnn-am1bcc-1.0.0.pt (AM1-BCC surrogate)",
        "ligand_forcefield": "openff-2.1.0 (Sage)",
    }
    json.dump(meta, open(os.path.join(outdir, "ligand_splice.json"), "w"), indent=2)
    return system, new_positions


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default=None)
    a = ap.parse_args()
    names = [a.only] if a.only else ["Apo"]
    for nm in names:
        build(nm)
