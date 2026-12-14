
from PIL import Image
im = Image.open("ra_koa_study/manuscript_figures/Figure3_SingleCell_Atlas_And_Trajectories.png")
w, h = im.size
crop = im.crop((0, int(h*0.31), w, int(h*0.645)))
crop = crop.resize((int(crop.width*0.60), int(crop.height*0.60)), Image.LANCZOS)
crop.save("ra_koa_study/results/_fig3c_final.png")
print(crop.size)
