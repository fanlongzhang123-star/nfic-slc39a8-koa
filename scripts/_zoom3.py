
import sys
sys.stdout.reconfigure(encoding="utf-8")
from PIL import Image
im = Image.open("supplementary_materials/FigureS6_MembraneMD_Story.png").convert("RGB")
c = im.crop((2860, 2830, 4420, 2950)); c = c.resize((int(c.width*1.2), int(c.height*2.0)), Image.LANCZOS); c.save("../_s6_xlab3.png")
print(c.size)
