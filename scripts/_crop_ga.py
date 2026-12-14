
import sys
sys.stdout.reconfigure(encoding="utf-8")
from PIL import Image
im = Image.open(r"submission_JTM/graphical_abstract.png")
w,h = im.size
print(w,h)
boxes = {
 "ga_p1": (20, 380, 470, 756),
 "ga_p2": (470, 110, 900, 756),
 "ga_p3": (900, 110, 1344, 756),
}
for k,b in boxes.items():
    c = im.crop(b)
    c = c.resize((c.width*2, c.height*2), Image.LANCZOS)
    c.save(f"../_crop_{k}.png")
    print(k, c.size)
