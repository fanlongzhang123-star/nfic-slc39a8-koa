
import sys, os
sys.stdout.reconfigure(encoding="utf-8")
from PIL import Image
mapping = {
 "Figure2_ML_HubGenes_And_MasterTFs": "Figure2_ML_HubGenes_And_MasterTFs",
 "Figure3_SingleCell_Atlas_And_Trajectories": "Figure3_SingleCell_Atlas_And_Trajectories",
 "Figure5_OptionA_Trajectory_ECM_ExternalVal": "Figure5_OptionA_Trajectory_ECM_ExternalVal",
 "Figure6_SLC39A8_Structural_VirtualScreening": "Figure6_SLC39A8_Structural_VirtualScreening",
 "Figure7_Perturbation_TwoArms": "Figure7_Perturbation_TwoArms",
}
for src, dst in mapping.items():
    s = f"manuscript_figures/{src}.png"
    d = f"submission_JTM/02_Main_Figures/{dst}.tif"
    im = Image.open(s).convert("RGB")
    im.save(d, format="TIFF", compression="tiff_lzw", dpi=(300, 300))
    print(dst, im.size, round(os.path.getsize(d)/1e6,2), "MB")
