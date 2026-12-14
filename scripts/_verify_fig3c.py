
import os
from docx import Document
for tag,path in [("EN","ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v18.docx"),
                 ("ZH","ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v16.docx")]:
    d=Document(path)
    t72=d.paragraphs[72].text; t171=d.paragraphs[171].text
    key = "GO enrichment concentrated" if tag=="EN" else "GO 层面显著富集"
    leg = "Sankey–bubble view" if tag=="EN" else "桑基–气泡图"
    print(tag, "| P072 has GO sentence:", key in t72, "| 3C citations in P072:", t72.count("3C")+t72.count("图 3C"))
    print("   legend C updated:", leg in t171, "| old text gone:", ("Sankey-bubble diagram of the nine" not in t171) if tag=="EN" else ("流带宽度与气泡面积对应通讯评分" not in t171))
print()
for p in ["ra_koa_study/submission_package/02_Figures/Figure3_SingleCell_Atlas_And_Trajectories.tif",
          "ra_koa_study/manuscript_figures/Figure3_SingleCell_Atlas_And_Trajectories.png"]:
    print(os.path.getsize(p), p)
