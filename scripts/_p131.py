
from docx import Document
pe = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx").paragraphs
pz = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx").paragraphs
print("EN53:", pe[53].text[:700]); print()
print("ZH53:", pz[53].text[:700]); print()
print("EN131:", pe[131].text[:900]); print()
print("ZH131:", pz[131].text[:900])
