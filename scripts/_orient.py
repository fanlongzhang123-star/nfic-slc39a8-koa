
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, mdtraj as md
t = md.load_pdb("results/md/systems/ApoFL/topology.pdb")
top = t.topology; xyz = t.xyz[0]
z = {}
for r in top.residues:
    if r.chain.index == 0 and r.resSeq is not None:
        ca = [a.index for a in r.atoms if a.name == "CA"]
        if ca: z[r.resSeq] = float(xyz[ca[0], 2])
dom = {
 "Nterm 1-22 (cyto)": (1,22), "23-132 (extracell)": (23,132), "154-160 (cyto)": (154,160),
 "182-191 (extracell)": (182,191), "213-365 (cyto)": (213,365), "224-296": (224,296),
 "387-388 (extracell)": (387,388), "410-429 (cyto)": (410,429), "451-460 (extracell)": (451,460),
}
for k,(a,b) in dom.items():
    v = [z[i] for i in range(a,b+1) if i in z]
    print(f"{k:24s} n={len(v):3d} mean_z={np.mean(v):+.2f}  min={min(v):+.2f} max={max(v):+.2f}")
# hydrophobic core of TM helices
tm = list(range(122,143))+list(range(159,178))+list(range(206,232))+list(range(256,269))+list(range(309,349))+list(range(373,451))
tmz=[z[i] for i in tm if i in z]
print("\nTM residues mean_z", round(np.mean(tmz),2), "min",round(min(tmz),2),"max",round(max(tmz),2))
# per-50-residue profile
for a in range(1,461,50):
    v=[z[i] for i in range(a,min(a+49,460)+1) if i in z]
    if v: print(f"res {a:3d}-{a+49:3d}: mean {np.mean(v):+.2f}  ({min(v):+.2f}..{max(v):+.2f})")
