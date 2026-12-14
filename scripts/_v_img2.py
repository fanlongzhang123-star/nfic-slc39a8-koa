
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
for src, dst in [("ra_koa_study/submission_package/02_Figures/Figure2_ML_HubGenes_And_MasterTFs.tif", "ra_koa_study/results/_prev_fig2.png"),
                 ("ra_koa_study/submission_package/02_Figures/Figure5_OptionA_Trajectory_ECM_ExternalVal.tif", "ra_koa_study/results/_prev_fig5.png")]:
    im = Image.open(src).convert("RGB")
    w, h = im.size
    s = min(1.0, 1500.0 / max(w, h))
    if s < 1.0: im = im.resize((int(w*s), int(h*s)), Image.LANCZOS)
    im.save(dst); print(dst, im.size)
