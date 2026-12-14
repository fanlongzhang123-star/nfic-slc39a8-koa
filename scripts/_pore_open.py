
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, mdtraj as md
t = md.load_pdb("results/md/systems/ApoFL/topology.pdb")
top = t.topology; xyz = t.xyz[0]
pore_ids = [310,311,314,347,351,410,414]
cent=[]
for r in top.residues:
    if r.resSeq in pore_ids and r.chain.index==0:
        for a in r.atoms:
            if a.name=="CA": cent.append(xyz[a.index])
c = np.mean(cent, axis=0)
print("pore centroid", np.round(c,2), "n", len(cent))
sel_res = {r.index: r for r in top.residues}
prot=[]; wat=[]
for a in top.atoms:
    r = a.residue
    if r.name in ("HOH","WAT"): wat.append(a.index)
    elif r.chain.index==0 and a.element is not None and a.element.symbol != "H": prot.append(a.index)
P = xyz[prot]; W = xyz[wat]
def prof(X, label):
    d = X - c
    r = np.sqrt(d[:,0]**2 + d[:,1]**2)
    z = d[:,2]
    print(label, "total", len(X))
    for lo in range(-60, 61, 10):
        m = (z>=lo/10.0) & (z<(lo+10)/10.0) & (r<1.0)
        if m.sum():
            print(f"  z {lo/10:+.0f} to {(lo+10)/10:+.0f} nm, r<1nm: n={m.sum():4d}")
prof(P,"protein heavy")
prof(W,"water O")
