
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from PIL import Image
im = Image.open("supplementary_materials/FigureS6_MembraneMD_Story.png").convert("RGB")
a = np.array(im); H,W,_ = a.shape
print("size", W, H)
# find vertical white gap between panel C and D in bottom half
band = a[2100:2900, :, :]
nonwhite = (band.max(axis=2) < 245).sum(axis=0)
cols = [x for x in range(1500, 2600) if nonwhite[x] == 0]
print("white columns 1500-2600:", (cols[0], cols[-1]) if cols else None)
rowsband = a[:, 1900:4700, :]
nonwhite_r = (rowsband.max(axis=2) < 245).sum(axis=1)
rows = [y for y in range(1900, 2300) if nonwhite_r[y] == 0]
print("white rows 1900-2300:", (rows[0], rows[-1]) if rows else None)
# sample colors at bar interiors
for name,(x,y) in {"tas_r1":(3020,2820),"mel_r1":(3620,2820),"def_r1":(4230,2650),"def_r2":(4520,2650)}.items():
    print(name, x, y, a[y,x])
