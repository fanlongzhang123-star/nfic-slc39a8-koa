"""Stage 7b — assemble the full-length SLC39A8 membrane system by grafting.

Why not `Modeller.addMembrane` on the full-length model?
-------------------------------------------------------
addMembrane builds a lipid patch, then ramps the protein from a scaled
(compressed) position to its real position while stepping Langevin dynamics
(modeller.py L1616-1626). With a 460-residue model carrying two disordered
appendages (N-terminal 1-125 and loop 224-296) the ramp drives atoms through the
patch and the integrator raises `Particle coordinate is NaN`. Running it on the
CPU platform does not fail but takes >20 min and is still fragile.

Strategy used here
------------------
The membrane that already exists around the *trimmed* receptor is physically
valid for the full-length protein too: the two models differ only by segments
1-125 and 224-296, which sit outside the bilayer in bulk solvent. We therefore

  1. take the equilibrated/rebuilt membrane patch from `systems/Apo`,
  2. recover the rigid transform that maps the trimmed receptor into that frame,
  3. apply it to the full-length model,
  4. delete only those waters that clash with the grafted segments,
  5. rebuild the System with the identical force field / nonbonded settings.

Output: results/md/systems/ApoFL/{system.xml, topology.pdb, positions.npy, build.json}
"""
import os
import json
import shutil
from collections import Counter
import numpy as np

from openmm import unit, XmlSerializer
from openmm.app import PDBFile, ForceField, PME, HBonds

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(ROOT, "results", "md")
SYSROOT = os.path.join(MD, "systems")
SRC_NAME = "Apo"
DST_NAME = "ApoFL"
TRIM = os.path.join(MD, "receptor_prepared.pdb")
FULL = os.path.join(MD, "receptor_full_prepared.pdb")
FF_FILES = ["amber14-all.xml", "amber14/tip3p.xml"]

PROTEIN_RES = set()
WATER_RES = {"HOH", "WAT"}
ION_RES = {"NA", "CL", "Na+", "Cl-"}
LIPID_RES = {"POP", "POPC"}


def kabsch(P, Q):
    Pc, Qc = P.mean(0), Q.mean(0)
    H = (P - Pc).T @ (Q - Qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, Qc - R @ Pc


def splice_ligand(ligand, lig_sdf, system, positions, lig_xyz, outdir, topology=None):
    """Append SMIRNOFF ligand particles and intramolecular forces to the AMBER System.

    The ligand atoms are also appended to `topology` when supplied. That is
    mandatory: DCDReporter builds its frame size from the topology atom count, so a
    topology that omits the ligand raises
    `The number of positions must match the number of atoms` on the first frame.
    """
    from openff.toolkit import Molecule as OFFMolecule, ForceField as OFFF
    from openmm.app import Element

    mol = OFFMolecule.from_file(lig_sdf, allow_undefined_stereo=True)
    try:
        mol.assign_partial_charges("openff-gnn-am1bcc-1.0.0.pt")
        charge_model = "NAGL openff-gnn-am1bcc-1.0.0 (AM1-BCC surrogate)"
    except Exception as exc:
        raise RuntimeError(f"NAGL charges unavailable for {ligand}: {exc}")
    off_ff = OFFF("openff-2.1.0.offxml")
    lig_sys = off_ff.create_openmm_system(mol.to_topology(), charge_from_molecules=[mol])

    offset = system.getNumParticles()
    n_lig = lig_sys.getNumParticles()
    if n_lig != len(lig_xyz):
        raise RuntimeError(f"{ligand}: ligand atom count {n_lig} != pose atoms {len(lig_xyz)}")

    tgt_nb = next(f for f in system.getForces() if f.__class__.__name__ == "NonbondedForce")
    src_nb = next(f for f in lig_sys.getForces() if f.__class__.__name__ == "NonbondedForce")
    for i in range(n_lig):
        system.addParticle(lig_sys.getParticleMass(i))
        tgt_nb.addParticle(*src_nb.getParticleParameters(i))
    for k in range(src_nb.getNumExceptions()):
        a, b, qq, ss, ee = src_nb.getExceptionParameters(k)
        tgt_nb.addException(a + offset, b + offset, qq, ss, ee)

    for cls in ("HarmonicBondForce", "HarmonicAngleForce", "PeriodicTorsionForce"):
        try:
            tgt = next(f for f in system.getForces() if f.__class__.__name__ == cls)
        except StopIteration:
            continue
        src = next(f for f in lig_sys.getForces() if f.__class__.__name__ == cls)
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
                a, b, c, d2, per, phase, kk = src.getTorsionParameters(k)
                tgt.addTorsion(a + offset, b + offset, c + offset, d2 + offset, per, phase, kk)

    n_constraints = 0
    for k in range(lig_sys.getNumConstraints()):
        a, b, dist = lig_sys.getConstraintParameter(k) if hasattr(lig_sys, "getConstraintParameter") \
            else lig_sys.getConstraintParameters(k)
        system.addConstraint(a + offset, b + offset, dist)
        n_constraints += 1

    heavy = [i for i, a in enumerate(mol.atoms) if a.symbol != "H"]
    json.dump({"n_ligand_atoms": n_lig, "ligand_offset": offset,
               "xh_constraints": n_constraints, "heavy_atom_indices": heavy,
               "charge_model": charge_model,
               "ligand_forcefield": "openff-2.1.0 (Sage)"},
              open(os.path.join(outdir, "ligand_splice.json"), "w"), indent=2)
    print(f"[graft] ligand spliced: {n_lig} atoms at offset {offset}, "
          f"{n_constraints} X-H constraints")

    # append the ligand to the topology so that reporters see the right atom count
    if topology is not None:
        chain = topology.addChain("Z")
        res = topology.addResidue("LIG", chain, "1")
        atom_map = {}
        for i, a in enumerate(mol.atoms):
            # OpenFF atom names are usually empty; PDB needs a unique 4-char name or
            # the file is re-read as duplicate atoms and the ligand is truncated.
            name = f"{a.symbol}{i + 1}"[:4]
            atom_map[i] = topology.addAtom(name, Element.getBySymbol(a.symbol), res, str(i + 1))
        for b in mol.bonds:
            topology.addBond(atom_map[b.atom1_index], atom_map[b.atom2_index])
        assert topology.getNumAtoms() == offset + n_lig, (
            f"topology atoms {topology.getNumAtoms()} != system particles {offset + n_lig}")
        print(f"[graft] topology extended with the ligand -> {topology.getNumAtoms()} atoms")

    return system, np.vstack([positions, lig_xyz])


def main(ligand=None):
    src = os.path.join(SYSROOT, SRC_NAME)
    dst = os.path.join(SYSROOT, f"{ligand}FL" if ligand else DST_NAME)
    os.makedirs(dst, exist_ok=True)

    top = PDBFile(os.path.join(src, "topology.pdb")).topology
    pos = np.load(os.path.join(src, "positions.npy"))

    atoms = list(top.atoms())
    resnames = [a.residue.name for a in atoms]

    # split the trimmed membrane system into protein and environment
    prot_idx = np.array([i for i, rn in enumerate(resnames) if rn not in WATER_RES
                         and rn not in ION_RES and rn not in LIPID_RES])
    prot_set = set(prot_idx.tolist())
    env_idx = np.array([i for i in range(len(atoms)) if i not in prot_set])
    print(f"[graft] membrane system: {len(atoms)} atoms | protein {len(prot_idx)} | environment {len(env_idx)}")

    n_res_prot = len({a.residue.index for i, a in enumerate(atoms) if i in prot_set})
    print(f"[graft] protein residues in membrane build: {n_res_prot} (expected 262)")

    # ---- recover the rigid transform trimmed-receptor -> membrane frame ------
    trim = PDBFile(TRIM)
    t_ca = np.array([p.value_in_unit(unit.nanometer) for a, p in zip(trim.topology.atoms(), trim.positions)
                     if a.name == "CA"])
    m_ca, seen = [], set()
    for i, a in enumerate(atoms):
        if a.name == "CA" and a.residue.index not in seen and i in prot_set:
            seen.add(a.residue.index)
            m_ca.append(pos[i])
    m_ca = np.array(m_ca)
    assert len(t_ca) == len(m_ca), f"CA count mismatch {len(t_ca)} vs {len(m_ca)}"
    R, t = kabsch(t_ca, m_ca)
    resid = np.abs((t_ca @ R.T + t) - m_ca).max()
    print(f"[graft] transform residual: {resid:.2e} nm")
    assert resid < 1e-4, "membrane frame is not a rigid transform of the trimmed receptor"

    # ---- transform the full-length model ------------------------------------
    full = PDBFile(FULL)
    full_xyz = np.array(full.positions.value_in_unit(unit.nanometer)) @ R.T + t
    full_res = list(full.topology.residues())
    print(f"[graft] full-length model: {len(full_res)} residues, {len(full_xyz)} atoms")

    # The trimmed receptor is exactly full-length residues 126-223 + 297-460, so
    # the grafted segments are ordinal ranges 1-125 and 224-296 of the full model.
    grafted_ord = list(range(0, 125)) + list(range(223, 296))
    graft_res_idx = {full_res[i].index for i in grafted_ord}
    graft_atoms = [a.index for a in full.topology.atoms() if a.residue.index in graft_res_idx]
    print(f"[graft] grafted residues: {len(grafted_ord)} "
          f"(1-125 N-terminal region + 224-296 loop), {len(graft_atoms)} atoms")

    # ---- optional ligand at its full-length docked pose ----------------------
    lig_xyz = None
    lig_sdf = None
    if ligand:
        from rdkit import Chem
        lig_sdf = os.path.join(MD, "ligands_full", f"{ligand}_pose.sdf")
        m = Chem.MolFromMolFile(lig_sdf, removeHs=False)
        if m is None:
            raise RuntimeError(f"cannot read {lig_sdf} - run stage7c_full_ligand_prep.py first")
        conf = m.GetConformer()
        pucka = np.array([list(conf.GetAtomPosition(i)) for i in range(m.GetNumAtoms())])
        lig_xyz = (pucka / 10.0) @ R.T + t          # A -> nm, then into the membrane frame
        print(f"[graft] ligand {ligand}: {m.GetNumAtoms()} atoms, "
              f"centroid {np.round(lig_xyz.mean(0), 2)} nm")

    # ---- drop waters clashing with the grafted segments / ligand ------------
    water_res_idx = [a.residue.index for i, a in enumerate(atoms)
                     if i in set(env_idx.tolist()) and a.residue.name in WATER_RES]
    water_res_u = sorted(set(water_res_idx))
    keep_env = np.ones(len(env_idx), dtype=bool)
    env_pos = pos[env_idx]
    graft_xyz = full_xyz[graft_atoms]
    d = np.linalg.norm(env_pos[:, None, :] - graft_xyz[None, :, :], axis=2)
    clash = d.min(axis=1) < 0.16
    if lig_xyz is not None:
        dlig = np.linalg.norm(env_pos[:, None, :] - lig_xyz[None, :, :], axis=2)
        clash |= dlig.min(axis=1) < 0.16
    # remove whole water molecules that clash, keep ions and lipids untouched
    is_water = np.array([atoms[i].residue.name in WATER_RES for i in env_idx])
    bad_res = {atoms[i].residue.index for i, c in zip(env_idx, clash) if c and atoms[i].residue.name in WATER_RES}
    drop = np.array([(atoms[i].residue.index in bad_res) and atoms[i].residue.name in WATER_RES
                     for i in env_idx])
    keep_env &= ~drop

    # ---- neutralise the charge difference introduced by the graft -----------
    # addMembrane neutralised the *trimmed* receptor, so the grafted segments add
    # their own net charge. Compensate by dropping the equivalent number of
    # counter-ions from the bulk solvent (they are ~30 of each, so the ionic
    # strength change is negligible).
    def net_q(pdb):
        c = Counter(r.name for r in pdb.topology.residues())
        return c["ARG"] + c["LYS"] - c["ASP"] - c["GLU"]

    delta = net_q(full) - net_q(PDBFile(TRIM))       # negative => system is too negative
    n_comp = int(round(abs(delta)))
    comp_note = "none"
    if n_comp:
        target = "CL" if delta < 0 else "NA"
        seen = 0
        for j, i in enumerate(env_idx):
            if seen >= n_comp:
                break
            if keep_env[j] and atoms[i].residue.name == target:
                keep_env[j] = False
                seen += 1
        # the ion residue consists of a single atom for NA/CL in this force field
        comp_note = f"removed {seen} {target} to compensate delta={delta:+d}"
    print(f"[graft] charge compensation: {comp_note}")
    print(f"[graft] waters removed for clashes: {len(bad_res)} molecules "
          f"({int(drop.sum())} atoms)")

    # ---- assemble a new Topology programmatically ----------------------------
    # A PDB round-trip destroys the intramolecular connectivity of POPC (no CONECT
    # records), so the ForceField cannot type the lipids. We therefore copy the
    # topology object graph directly, which preserves every bond.
    from openmm.app import Topology
    from openmm import Vec3

    newtop = Topology()
    prot_chain = newtop.addChain("A")
    amap = {}
    for res in full.topology.residues():
        nres = newtop.addResidue(res.name, prot_chain, res.id, res.insertionCode)
        for a in res.atoms():
            amap[a] = newtop.addAtom(a.name, a.element, nres, a.id)
    for b1, b2 in full.topology.bonds():
        newtop.addBond(amap[b1], amap[b2])
    prot_n_atoms = len(amap)

    # environment residues that survive the water-clash filter
    kept = set(env_idx[keep_env].tolist())
    added = 0
    chain_of = {}
    for res in top.residues():
        if res.name not in LIPID_RES and res.name not in WATER_RES and res.name not in ION_RES:
            continue
        idxs = [a.index for a in res.atoms()]
        if not all(i in kept for i in idxs):
            continue
        key = "L" if res.name in LIPID_RES else ("W" if res.name in WATER_RES else "I")
        if key not in chain_of:
            chain_of[key] = newtop.addChain(key)
        nres = newtop.addResidue(res.name, chain_of[key], res.id)
        rmap = {}
        for a in res.atoms():
            rmap[a] = newtop.addAtom(a.name, a.element, nres, a.id)
        for b1, b2 in res.bonds():
            newtop.addBond(rmap[b1], rmap[b2])
        added += len(idxs)
    print(f"[graft] topology rebuilt: {newtop.getNumResidues()} residues, "
          f"{newtop.getNumAtoms()} atoms (protein {prot_n_atoms} + environment {added})")

    combined_xyz = np.vstack([full_xyz, pos[env_idx[keep_env]]])
    assert combined_xyz.shape[0] == newtop.getNumAtoms(), "position/topology length mismatch"

    # newpdb is only a thin carrier of topology + positions for the writer below
    class _Carrier:
        pass

    newpdb = _Carrier()
    newpdb.topology = newtop
    newpdb.positions = combined_xyz * unit.nanometer

    # periodic box comes from the source membrane system
    box = top.getPeriodicBoxVectors()
    newpdb.topology.setPeriodicBoxVectors(box)

    ff = ForceField(*FF_FILES)
    system = ff.createSystem(
        newpdb.topology,
        nonbondedMethod=PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=HBonds,
        rigidWater=True,
        ewaldErrorTolerance=1e-4,
        removeCMMotion=True,
    )
    system.setDefaultPeriodicBoxVectors(*box)

    positions = np.array(newpdb.positions.value_in_unit(unit.nanometer))
    n_membrane_atoms = system.getNumParticles()

    if lig_xyz is not None:
        system, positions = splice_ligand(ligand, lig_sdf, system, positions, lig_xyz,
                                          dst, topology=newpdb.topology)
        newpdb.positions = positions * unit.nanometer
        # the analysis topology must also describe the ligand for atom bookkeeping,
        # but rows for ligand atoms are appended after the membrane block so the
        # existing CA indices stay valid

    nbf = next(f for f in system.getForces() if f.__class__.__name__ == "NonbondedForce")
    q = sum(nbf.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
            for i in range(system.getNumParticles()))

    with open(os.path.join(dst, "system.xml"), "w") as f:
        f.write(XmlSerializer.serialize(system))
    with open(os.path.join(dst, "topology.pdb"), "w") as f:
        PDBFile.writeFile(newpdb.topology, newpdb.positions, f)
    np.save(os.path.join(dst, "positions.npy"), positions)
    # protein Cα only: restrict to the membrane block so a ligand atom accidentally
    # named "CA" can never leak in
    ca_idx = [a.index for a in newpdb.topology.atoms()
              if a.name == "CA" and a.index < n_membrane_atoms]
    json.dump({"n_atoms_membrane": n_membrane_atoms, "CA_indices": ca_idx},
              open(os.path.join(dst, "atoms.json"), "w"))

    box_nm = np.array([[x for x in v.value_in_unit(unit.nanometer)] for v in box], dtype=float)
    meta = {
        "system": f"{ligand}FL" if ligand else DST_NAME,
        "ligand": ligand,
        "method": "graft full-length model onto the trimmed-receptor membrane patch",
        "n_atoms": int(system.getNumParticles()),
        "n_atoms_full_length_protein": int(len(full_xyz)),
        "n_residues_protein": int(full.topology.getNumResidues()),
        "grafted_residues": int(len(grafted_ord)),
        "waters_removed": int(len(bad_res)),
        "net_charge_e": round(float(q), 3),
        "box_nm": np.round(box_nm, 3).tolist(),
        "forcefield": "amber14 ff14SB + lipid17 + tip3p",
    }
    json.dump(meta, open(os.path.join(dst, "build.json"), "w"), indent=2)
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--ligand", default=None,
                    help="ligand name; enables the pose splice (e.g. Tasquinimod)")
    a = ap.parse_args()
    main(ligand=a.ligand)
