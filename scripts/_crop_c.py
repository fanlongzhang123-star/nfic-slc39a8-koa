
from PIL import Image
im = Image.open("ra_koa_study/manuscript_figures/Figure3_SingleCell_Atlas_And_Trajectories.png")
w, h = im.size
crop = im.crop((0, int(h*0.29), w, int(h*0.60)))
crop.save("ra_koa_study/results/_fig3c_check.png")
print(crop.size)
