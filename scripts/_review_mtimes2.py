
import os, time
for p in [r"ra_koa_study/manuscript_polished_EN_v17.docx", r"ra_koa_study/manuscript_polished_ZH_v15.docx",
          r"ra_koa_study/submission_JTM/01_Manuscript_EN_JTM.docx", r"ra_koa_study/submission_JTM/01b_Manuscript_ZH.docx",
          r"ra_koa_study/supplementary_materials/Supplementary_Information_OptionA_RA_KOA.docx",
          r"ra_koa_study/submission_JTM/03_Supplementary/Supplementary_Information_OptionA_RA_KOA.docx"]:
    print(time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(os.path.getmtime(p))), os.path.getsize(p), p)
