
from docx import Document
for tag, path in [("EN","ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v18.docx"),
                  ("ZH","ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v16.docx")]:
    d = Document(path); t = d.paragraphs[72].text
    print("=====", tag)
    print(t[-420:])
    print()
