
from docx import Document
for tag, path in [("EN","ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v18.docx"),
                  ("ZH","ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v16.docx")]:
    d = Document(path); t = d.paragraphs[157].text
    print(tag, "| URL:", "github.com/fanlongzhang123-star/nfic-slc39a8-koa" in t,
          "| DOI:", "10.5281/zenodo.25160792" in t,
          "| placeholder:", ("to be inserted" in t) or ("投稿前填入" in t))
    i = t.find("github.com")
    print("   ", t[max(0,i-80):i+150])
for line in open("ra_koa_study/submission_package/04_Documents/Submission_Checklist.txt", encoding="utf-8"):
    if "Repository and DOI" in line:
        print("CHK:", line.rstrip())
