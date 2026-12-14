
from PIL import Image
im = Image.open("ra_koa_study/results/_prev_fig2.png")
w, h = im.size
# panel B occupies right half of top row
crop = im.crop((int(w*0.60), int(h*0.55), int(w*0.85), int(h*0.95)))
crop = crop.resize((crop.width*3, crop.height*3), Image.LANCZOS)
crop.save("ra_koa_study/results/_prev_fig2crop.png")
print(crop.size)
