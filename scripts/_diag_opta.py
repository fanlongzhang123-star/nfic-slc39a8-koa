
import re
from docx import Document
for tag, path in [("EN","ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"),
                  ("ZH","ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx")]:
    d = Document(path)
    print("=====", tag)
    for i, p in enumerate(d.paragraphs):
        t = p.text
        if "option_a" in t or "Option A" in t or "OptionA" in t:
            for m in re.finditer(r"option_a\w*|Option ?A\w*", t):
                print(" P%03d ...%s..." % (i, t[max(0,m.start()-60):m.end()+30]))
    if tag == "ZH":
        for i, p in enumerate(d.paragraphs):
            if "Kim" in p.text and ("等人" in p.text):
                for m in re.finditer(r"Kim[^。]{0,40}", p.text):
                    print(" KIM P%03d: %s" % (i, m.group(0)))
