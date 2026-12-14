
import sys
sys.stdout.reconfigure(encoding="utf-8")
from PIL import Image
im = Image.open("supplementary_materials/FigureS6_MembraneMD_Story.png").convert("RGB")
c = im.crop((2880, 2615, 4400, 2705)); c = c.resize((int(c.width*1.3), int(c.height*2.2)), Image.LANCZOS); c.save("../_s6_xlab2.png")
print(c.size)
