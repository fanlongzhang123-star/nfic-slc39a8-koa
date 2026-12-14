
import os, re, glob
from docx import Document
EN="ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v18.docx"
ZH="ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v16.docx"
te="\n".join(p.text for p in Document(EN).paragraphs)
tz="\n".join(p.text for p in Document(ZH).paragraphs)
print("six-helix in EN:", "six-helix" in te, "| 六跨膜 in ZH:", "六跨膜" in tz)
print("six core helices:", "six core helices" in te)
# repo README limitations
rp = "ra_koa_study/repo_public/README.md"
txt = open(rp, encoding="utf-8").read()
print("repo README has stale note:", "replica_comparison" in txt, "| mentions -0.773:", "-0.773" in txt)
print("---- repo README known-limitations excerpt")
i = txt.find("Known limitations")
print(txt[i:i+700] if i>=0 else "no section")
