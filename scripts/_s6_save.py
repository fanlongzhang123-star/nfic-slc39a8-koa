
import sys, shutil, os
sys.stdout.reconfigure(encoding="utf-8")
from PIL import Image
src = "supplementary_materials/FigureS6_MembraneMD_Story.png"
shutil.copy2(src, "supplementary_materials/_FigureS6_prev.png")
im = Image.open("../_S6_test.png")
print("new size", im.size)
im.save(src, format="PNG", dpi=(300, 300))
print("saved", os.path.getsize(src))
shutil.copy2(src, "submission_JTM/03_Supplementary/FigureS6_MembraneMD_Story.png")
print("copied")
