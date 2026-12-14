
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
from PIL import Image
im = Image.open("supplementary_materials/FigureS6_MembraneMD_Story.png").convert("RGB")
a = np.array(im); H, W, _ = a.shape
print("size", W, H)
g = a.mean(axis=2)
dark = g < 130
# region bottom-right
x0, x1, y0, y1 = 2600, 4600, 1900, 2964
rows = [(y, int(dark[y, x0:x1].sum())) for y in range(y0, y1)]
cols = [(x, int(dark[y0:y1, x].sum())) for x in range(x0, x1)]
top_rows = sorted(rows, key=lambda t: -t[1])[:8]
top_cols = sorted(cols, key=lambda t: -t[1])[:8]
print("rows with most dark:", top_rows)
print("cols with most dark:", top_cols)
# find leftmost/rightmost/top/bottom long lines
hr = [y for y, n in rows if n > 700]
vc = [x for x, n in cols if n > 350]
print("long horizontal lines y:", hr[:6], "...", hr[-6:] if hr else None)
print("long vertical lines x:", vc[:6], "...", vc[-6:] if vc else None)
