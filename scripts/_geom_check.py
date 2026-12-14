
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, mdtraj as md
p = "results/md/systems/ApoFL/topology.pdb"
t = md.load_pdb(p)
top = t.topology
print("atoms", top.n_atoms, "chains", sum(1 for _ in top.chains))
# classify residues
popc_p = []
prot = []
for res in top.residues:
    name = res.name
    if name in ("POPC","POP","PC"):
        for a in res.atoms:
            if a.name in ("P","P1"): popc_p.append(a.index)
    elif res.resSeq and name not in ("HOH","WAT","NA","CL","ZN","MNA"):
        prot.append(res.index)
zm = t.xyz[0,:,2]
print("POPC P mean z", np.mean(zm[popc_p]) if popc_p else None)
residx = {res.resSeq: res for res in top.residues}
def zrange(lo,hi):
    zs=[]
    for res in top.residues:
        if lo <= res.resSeq <= hi:
            for a in res.atoms:
                if a.name == "CA": zs.append(t.xyz[0,a.index,2])
    return (min(zs), max(zs), float(np.mean(zs))) if zs else None
print("CA z of 224-296:", zrange(224,296))
print("CA z of pore 310-414:", zrange(310,414))
print("CA z of all protein:", zrange(1,460))
# protein residue names sample
print([ (r.resSeq, r.name) for r in list(top.residues)[:5]])
print("residue names count:", len(set(r.name for r in top.residues)))
