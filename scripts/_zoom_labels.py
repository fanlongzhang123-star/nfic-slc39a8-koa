
import sys
sys.stdout.reconfigure(encoding="utf-8")
from PIL import Image
im = Image.open("supplementary_materials/FigureS6_MembraneMD_Story.png").convert("RGB")
c1 = im.crop((2900, 2590, 4400, 2665)); c1 = c1.resize((c1.width, c1.height*2), Image.LANCZOS); c1.save("../_s6_xlab.png")
c2 = im.crop((0, 1300, 110, 2000)); c2 = c2.rotate(-90, expand=True); c2 = c2.resize((c2.width*2, c2.height*2), Image.LANCZOS); c2.save("../_s6_rowlab.png")
print(c1.size, c2.size)
