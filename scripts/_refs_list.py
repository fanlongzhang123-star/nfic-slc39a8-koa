
import re
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx")
paras = [p.text for p in d.paragraphs]
refs = [t for t in paras[178:] if re.match(r"^\d+\.\s", t.strip())]
print("n refs:", len(refs))
for t in refs:
    t = t.strip()
    num = re.match(r"^(\d+)\.", t).group(1)
    year = re.findall(r"\b(19|20)\d{2}\b", t)
    years = re.findall(r"\b((?:19|20)\d{2})\b", t)
    pmid = re.findall(r"PMID:\s*(\d+)", t)
    authors = t.split(".")[0][len(num)+1:].strip()
    print(f"{num:>3} | {authors[:70]:70} | yr={years[:2]} | pmid={pmid}")
