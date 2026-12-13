"""Stage 7n (dynamics): per-frame pore distance, canonical contacts and ligand
internal strain energy straight from the production DCD.

Adds what the endpoint CSVs do not contain: ligand-COM to pore-C-alpha-centroid
distance over time, contact counts recomputed on a strict 3.55 A heavy-atom
criterion, and the ligand internal (bonded + 1-4) energy relative to a minimised
free-ligand reference.
"""
import os, sys, time
import numpy as np
import mdtraj as md
import pandas as pd
import openmm, openmm.app as app

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SYS = os.path.join(ROOT, "results", "md", "systems")
OUT = os.path.join(ROOT, "results", "md", "analysis")
PORE = [("CYS", 310), ("ASP", 311), ("HIS", 314), ("HIS", 347), ("ASP", 351), ("ASP", 410), ("GLU", 414)]
STRIDE = 10


def subset_system(system, nb, keep):
    keep = list(keep)
    remap = {a: i for i, a in enumerate(keep)}
    out = openmm.System()
    for a in keep:
        out.addParticle(system.getParticleMass(a))
    for f in system.getForces():
        cn = type(f).__name__
        if cn == "HarmonicBondForce":
            nf = openmm.HarmonicBondForce()
            for i in range(f.getNumBonds()):
                a, b, r, k = f.getBondParameters(i)
                if a in remap and b in remap:
                    nf.addBond(remap[a], remap[b], r, k)
            out.addForce(nf)
        elif cn == "HarmonicAngleForce":
            nf = openmm.HarmonicAngleForce()
            for i in range(f.getNumAngles()):
                a, b, c, t, k = f.getAngleParameters(i)
                if a in remap and b in remap and c in remap:
                    nf.addAngle(remap[a], remap[b], remap[c], t, k)
            out.addForce(nf)
        elif cn == "PeriodicTorsionForce":
            nf = openmm.PeriodicTorsionForce()
            for i in range(f.getNumTorsions()):
                a, b, c, d, per, phase, k = f.getTorsionParameters(i)
                if all(x in remap for x in (a, b, c, d)):
                    nf.addTorsion(remap[a], remap[b], remap[c], remap[d], per, phase, k)
            out.addForce(nf)
        elif cn == "NonbondedForce":
            nf = openmm.NonbondedForce()
            for a in keep:
                q, s, e = f.getParticleParameters(a)
                nf.addParticle(q, s, e)
            for i in range(f.getNumExceptions()):
                a, b, q, s, e = f.getExceptionParameters(i)
                if a in remap and b in remap:
                    nf.addException(remap[a], remap[b], q, s, e)
            nf.setNonbondedMethod(openmm.NonbondedForce.NoCutoff)
            out.addForce(nf)
    return out


def ligand_energy(sys_lig, pos, minimize=False):
    integ = openmm.VerletIntegrator(0.001)
    ctx = openmm.Context(sys_lig, integ, openmm.Platform.getPlatformByName("CPU"))
    ctx.setPositions(pos)
    if minimize:
        openmm.LocalEnergyMinimizer.minimize(ctx, 1e-3, 5000)
    e = ctx.getState(getEnergy=True).getPotentialEnergy()._value
    del ctx, integ
    return e


def run(name):
    d = os.path.join(SYS, name)
    t0 = time.time()
    system = openmm.XmlSerializer.deserialize(open(os.path.join(d, "system.xml")).read())
    top = app.PDBFile(os.path.join(d, "topology.pdb")).topology
    nb = [f for f in system.getForces() if isinstance(f, openmm.NonbondedForce)][0]
    atoms = list(top.atoms())
    lig_idx = [i for i, a in enumerate(atoms) if a.residue.name == "LIG"]
    sys_lig = subset_system(system, nb, lig_idx)
    print("%s: ligand atoms %d, subset forces %s (%.0fs)" % (name, len(lig_idx), [type(f).__name__ for f in sys_lig.getForces()], time.time() - t0), flush=True)

    traj = md.load(os.path.join(d, "production.dcd"), top=os.path.join(d, "topology.pdb"), stride=STRIDE)
    # mdtraj already converts the DCD's Angstrom records to nm (bond lengths verify: 0.152 nm).
    print("  loaded %d frames (%.0fs)" % (traj.n_frames, time.time() - t0), flush=True)

    lig_sel = traj.topology.select("resname LIG")
    t_atoms = list(traj.topology.atoms)
    keys = [f"{n}{i}" for n, i in PORE]
    ca = {k: [] for k in keys}
    heavy = {k: [] for k in keys}
    for a in t_atoms:
        try:
            key = f"{a.residue.name}{int(a.residue.resSeq)}"
        except (TypeError, ValueError):
            continue
        if key in ca and a.element is not None:
            if a.name == "CA" and a.element.symbol == "C":
                ca[key].append(a.index)
            if a.element.symbol != "H":
                heavy[key].append(a.index)
    pore_ca = np.concatenate([np.array(ca[k]) for k in keys])
    assert all(len(ca[k]) == 1 for k in keys), [k for k in keys if len(ca[k]) != 1]
    lig_com = md.compute_center_of_mass(traj.atom_slice(lig_sel))
    pore_cent = traj.xyz[:, pore_ca, :].mean(axis=1)
    delta = lig_com - pore_cent
    box = traj.unitcell_lengths
    delta -= box * np.round(delta / box)  # minimum image
    com_dist = np.linalg.norm(delta, axis=1)

    heavy_lig = [a.index for a in t_atoms if a.residue.name == "LIG" and a.element is not None and a.element.symbol != "H"]
    pairs, owner = [], []
    for k in keys:
        for x in heavy_lig:
            for y in heavy[k]:
                pairs.append((x, y)); owner.append(k)
    dist = md.compute_distances(traj, np.array(pairs), periodic=True)
    owner = np.array(owner)
    ncont = np.zeros(traj.n_frames, int)
    for k in keys:
        m = dist[:, owner == k].min(axis=1)
        ncont += (m <= 0.355).astype(int)

    e_int = np.array([ligand_energy(sys_lig, traj.xyz[i, lig_idx, :].copy()) for i in range(traj.n_frames)])

    # free-ligand reference: minimise from the lowest internal-energy frame
    ref_idx = int(np.argmin(e_int))
    e_min = ligand_energy(sys_lig, traj.xyz[ref_idx, lig_idx, :].copy(), minimize=True)
    print("  E_int traj min %.1f / free-min %.1f kJ/mol (%.0fs)" % (e_int.min(), e_min, time.time() - t0), flush=True)

    # DCDReporter wrote every 10 ps; mdtraj reports 'time' in ps assuming 1 ps/frame, so derive it.
    t = np.arange(traj.n_frames) * 0.01 * STRIDE
    df = pd.DataFrame(dict(frame=np.arange(traj.n_frames), time_ns=t,
                           com_to_pore_nm=com_dist, n_pore_contacts=ncont,
                           e_lig_internal_kjmol=e_int, strain_kjmol=e_int - e_min))
    df.to_csv(os.path.join(OUT, name, "dynamics_stats.csv"), index=False)
    print("  %s mean dist %.2f nm, >=2 contacts %.1f%%, strain mean %.1f sd %.1f" % (
        name, com_dist.mean(), 100 * (ncont >= 2).mean(), df.strain_kjmol.mean(), df.strain_kjmol.std()), flush=True)
    return df


if __name__ == "__main__":
    import pandas as pd
    for nm in sys.argv[1:] or []:
        run(nm)
