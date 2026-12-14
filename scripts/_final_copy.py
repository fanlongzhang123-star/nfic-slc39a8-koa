
import sys, shutil, os
sys.stdout.reconfigure(encoding="utf-8")
from PIL import Image
shutil.copy2("supplementary_materials/Supplementary_Information_OptionA_RA_KOA.docx",
             "submission_JTM/03_Supplementary/Supplementary_Information_OptionA_RA_KOA.docx")
print("supp copied", os.path.getsize("submission_JTM/03_Supplementary/Supplementary_Information_OptionA_RA_KOA.docx"))
im = Image.open("manuscript_figures/Figure1_MultiCohort_Immune_Subtypes.png").convert("RGB")
im.save("submission_JTM/02_Main_Figures/Figure1_MultiCohort_Immune_Subtypes.tif", format="TIFF",
        compression="tiff_lzw", dpi=(300,300))
print("fig1 tif", im.size, round(os.path.getsize("submission_JTM/02_Main_Figures/Figure1_MultiCohort_Immune_Subtypes.tif")/1e6,2), "MB")
