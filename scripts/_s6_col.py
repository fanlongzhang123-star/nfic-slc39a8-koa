
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
from PIL import Image
a = np.array(Image.open("supplementary_materials/FigureS6_MembraneMD_Story.png").convert("RGB"))
for name, (x, y) in {"tas_r1": (3020, 2800), "tas_r2": (3205, 2800), "mel_r1": (3610, 2800),
                     "mel_r2": (3800, 2800), "def_r1": (4190, 2450), "def_r2": (4350, 2450)}.items():
    print(name, a[y, x], a[y+10, x])
print()
print(pd.read_csv("results/md/analysis/mm_energy_summary.csv").to_string(index=False))
print()
print(pd.read_csv("results/md/analysis/mm_energy_summary_replica.csv").to_string(index=False))
