
from PIL import Image
im = Image.open("ra_koa_study/manuscript_figures/Figure3_SingleCell_Atlas_And_Trajectories.png")
w, h = im.size
crop = im.crop((0, int(h*0.30), w, int(h*0.665)))
crop = crop.resize((int(crop.width*0.62), int(crop.height*0.62)), Image.LANCZOS)
crop.save("ra_koa_study/results/_fig3c_check2.png")
print(crop.size)
