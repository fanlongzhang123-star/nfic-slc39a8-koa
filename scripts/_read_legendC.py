
from docx import Document
for tag, path in [("EN","ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v18.docx"),
                  ("ZH","ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v16.docx")]:
    d = Document(path)
    t = d.paragraphs[171].text
    i = t.find("(C)") if tag=="EN" else t.find("（C）")
    print("=====", tag, "P171 len", len(t))
    print(t[i:i+420] if i>=0 else t[:300])
    print()
