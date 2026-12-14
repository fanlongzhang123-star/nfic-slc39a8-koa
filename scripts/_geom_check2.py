
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, mdtraj as md
t = md.load_pdb("results/md/systems/ApoFL/topology.pdb")
top = t.topology; xyz = t.xyz[0]
P=[]; 
for res in top.residues:
    if res.name in ("POPC","POP","PC"):
        for a in res.atoms:
            if a.name in ("P","P1"): P.append(a.index)
pz = xyz[P,2]
print("P atoms", len(P), "upper mean", pz[pz>0].mean(), "lower mean", pz[pz<0].mean())
# protein chain0 residues
prot = [r for r in top.residues if r.chain.index==0 and r.resSeq is not None]
print("protein residues", len(prot), prot[0].name, prot[0].resSeq, prot[-1].resSeq)
zs = {}
for r in prot:
    ca = [a.index for a in r.atoms if a.name=="CA"]
    if ca: zs[r.resSeq] = float(xyz[ca[0],2])
# TM: |z|<1.3 and deep
tm = sorted([k for k,v in zs.items() if abs(v) < 1.2])
# contiguous ranges
rng=[]; 
for k in tm:
    if rng and k-rng[-1][-1]<=2: rng[-1].append(k)
    else: rng.append([k])
print("TM-like segments (|z|<1.2):", [(r[0],r[-1]) for r in rng if len(r)>=8])
hi = sorted([k for k,v in zs.items() if v>2.0]); lo = sorted([k for k,v in zs.items() if v<-2.0])
print("extreme +z residues count", len(hi), "min/max", (hi[0],hi[-1]) if hi else None)
print("extreme -z residues count", len(lo), "min/max", (lo[0],lo[-1]) if lo else None)
print("z at key residues:", {k: round(zs.get(k,0),2) for k in [224,254,296,310,314,391,414,460]})
