
import sys, collections
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from PIL import Image
a = np.array(Image.open("supplementary_materials/FigureS6_MembraneMD_Story.png").convert("RGB"))
sub = a[2284:2868, 2912:4394].reshape(-1, 3)
mx = sub.max(axis=1); mn = sub.min(axis=1)
sat = (mx - mn) / np.maximum(mx, 1)
col = sub[(sat > 0.25) & (mx > 60)]
cnt = collections.Counter(map(tuple, col[::3]))
for c, n in cnt.most_common(12):
    print(c, n)
