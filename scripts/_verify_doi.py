
from docx import Document
import re
for tag, path in [("EN","ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v18.docx"),
                  ("ZH","ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v16.docx")]:
    d = Document(path)
    t = d.paragraphs[157].text
    print(tag, "| has URL:", "github.com/fanlongzhang123-star/nfic-slc39a8-koa" in t,
          "| has DOI:", "10.5281/zenodo.25160792" in t, "| placeholder left:", "to be inserted" in t or "投稿前填入" in t)
    i = t.find("github.com")
    print("   ...", t[max(0,i-90):i+170].replace("\n"," "))
