import numpy as np
from Bio.PDB import PDBParser

st = PDBParser(QUIET=True).get_structure(
    "SLC39A8", r"d:\Antigravity-------01\ra_koa_study\results\option_a\SLC39A8_Q9C0K1_AF.pdb"
)[0]
ch = list(st.get_chains())[0]

pts = {}
print("=== Key Pore / Helical / Charged Residues (305-455 & D193/E197) ===")
for r in ch.get_residues():
    i = r.id[1]
    if i in (193, 197, 314, 318, 343, 344, 347, 348, 351, 391) or (
        r.get_resname() in ("HIS", "GLU", "ASP", "ASN", "CYS") and 305 <= i <= 455
    ):
        c = r["CA"].get_coord()
        pl = r["CA"].get_bfactor()
        pts[i] = (r.get_resname(), pl, c)
        print(f"  {r.get_resname():3s} {i:3d}: pLDDT={pl:5.1f}, coord=({c[0]:6.2f}, {c[1]:6.2f}, {c[2]:6.2f})")

print("\n=== Distances to E343/H347/E348/D351 (Canonical EEXPHEXGD ZIP Pore Center) ===")
if 347 in pts:
    c347 = pts[347][2]
    for idx, (rn, pl, cc) in sorted(pts.items()):
        print(f"  dist(HIS347, {rn}{idx}) = {np.linalg.norm(c347 - cc):5.2f} A")
