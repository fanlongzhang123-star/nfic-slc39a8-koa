
import sys, shutil, os
sys.stdout.reconfigure(encoding="utf-8")
import docx
shutil.copy2("supplementary_materials/Supplementary_Information_OptionA_RA_KOA.docx",
             "submission_JTM/03_Supplementary/Supplementary_Information_OptionA_RA_KOA.docx")
d = docx.Document("submission_JTM/03_Supplementary/Supplementary_Information_OptionA_RA_KOA.docx")
n_img = sum(1 for r in d.part.rels.values() if "image" in r.reltype)
print("supp docx images:", n_img, "| size", round(os.path.getsize("submission_JTM/03_Supplementary/Supplementary_Information_OptionA_RA_KOA.docx")/1e6,2), "MB")
for f in ["FigureS8_MD_statistics.png","FigureS10_Multidonor_Cartilage.png","FigureS6_MembraneMD_Story.png"]:
    print(f, round(os.path.getsize("submission_JTM/03_Supplementary/"+f)/1e6,2), "MB")
