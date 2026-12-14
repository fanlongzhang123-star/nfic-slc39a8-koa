
import sys
sys.stdout.reconfigure(encoding="utf-8")
from PIL import Image
im = Image.open("supplementary_materials/FigureS6_MembraneMD_Story.png").convert("RGB")
for name, box in {"q_br": (1840, 1900, 4766, 2964), "q_b": (1840, 1100, 4766, 1900)}.items():
    c = im.crop(box); c.save(f"../_{name}.png"); print(name, c.size)
