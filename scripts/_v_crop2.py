
from PIL import Image
im = Image.open("ra_koa_study/results/_prev_fig2.png")
w, h = im.size
crop = im.crop((int(w*0.56), int(h*0.02), int(w*0.80), int(h*0.50)))
crop = crop.resize((crop.width*3, crop.height*3), Image.LANCZOS)
crop.save("ra_koa_study/results/_prev_fig2B.png")
print(crop.size)
