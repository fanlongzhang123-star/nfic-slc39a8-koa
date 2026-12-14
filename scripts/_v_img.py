
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
pairs = [("ra_koa_study/submission_package/02_Figures/Figure6_SLC39A8_Structural_VirtualScreening.tif", "ra_koa_study/results/_prev_fig6.png"),
         ("ra_koa_study/submission_package/02_Figures/GraphicalAbstract.png", "ra_koa_study/results/_prev_ga.png"),
         ("ra_koa_study/submission_package/02_Figures/Figure7_Perturbation_TwoArms.tif", "ra_koa_study/results/_prev_fig7.png")]
for src, dst in pairs:
    im = Image.open(src)
    print(src.split("/")[-1], im.size, im.mode)
    im = im.convert("RGB")
    w, h = im.size
    scale = min(1.0, 1400.0 / max(w, h))
    if scale < 1.0:
        im = im.resize((int(w*scale), int(h*scale)), Image.LANCZOS)
    im.save(dst)
