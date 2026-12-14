
import sys
sys.stdout.reconfigure(encoding="utf-8")
from PIL import Image
im = Image.open("supplementary_materials/FigureS6_MembraneMD_Story.png")
print(im.size, im.mode)
c = im.crop((2000, 2050, 4766, 2800))
c.save("../_s6_d_crop.png")
print(c.size)
