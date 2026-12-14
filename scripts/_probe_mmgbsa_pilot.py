import os, sys, time
import openmm, openmm.app as app
from openmm.app.internal.customgbforces import GBSAOBC2Force

sysobj = sys.argv[1]
system = openmm.XmlSerializer.deserialize(open(os.path.join(sysobj, "system.xml")).read())
pdb = app.PDBFile(os.path.join(sysobj, "topology.pdb"))
atoms = list(pdb.topology.atoms())
nb = [f for f in system.getForces() if isinstance(f, openmm.NonbondedForce)][0]
q = [nb.getParticleParameters(i)[0]._value for i in range(system.getNumParticles())]

AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL HID HIE HIP CYX ASH GLH LYN".split())
SKIP = {"HOH", "POP", "NA", "CL", "K", "SOL"}
prot = [i for i, a in enumerate(atoms) if a.residue.name in AA]
lig = [i for i, a in enumerate(atoms) if a.residue.name not in AA and a.residue.name not in SKIP]
print("protein %d  ligand %d  ligand_res=%s" % (len(prot), len(lig), sorted({atoms[i].residue.name for i in lig})))

def gb_energy(idx, params):
    f = GBSAOBC2Force(soluteDielectric=1.0, solventDielectric=78.5, SA="ACE")
    s = openmm.System()
    for i in idx:
        s.addParticle(1.0)
        f.addParticle([q[i], params[i][0], params[i][1]])
    f.finalize()
    f.setNonbondedMethod(openmm.CustomNonbondedForce.NoCutoff)
    s.addForce(f)
    ctx = openmm.Context(s, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("CPU"))
    ctx.setPositions([pdb.positions[i] for i in idx])
    e = ctx.getState(getEnergy=True).getPotentialEnergy()._value
    del ctx
    return e

t = time.time(); params = GBSAOBC2Force.getStandardParameters(pdb.topology); print("radii %.1fs" % (time.time() - t))
t = time.time(); e_prot = gb_energy(prot, params); print("E_GB protein = %.1f kJ/mol (%.1fs)" % (e_prot, time.time() - t))
t = time.time(); e_lig = gb_energy(lig, params); print("E_GB ligand  = %.1f kJ/mol (%.1fs)" % (e_lig, time.time() - t))
t = time.time(); e_cpx = gb_energy(prot + lig, params); print("E_GB complex = %.1f kJ/mol (%.1fs)" % (e_cpx, time.time() - t))
print("dG_GB_desolv = %.1f kJ/mol" % (e_cpx - e_prot - e_lig))
