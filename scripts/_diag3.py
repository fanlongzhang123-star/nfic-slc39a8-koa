
import re
from docx import Document
EN="ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v18.docx"
ZH="ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v16.docx"
pe=Document(EN).paragraphs; pz=Document(ZH).paragraphs
te="\n".join(p.text for p in pe); tz="\n".join(p.text for p in pz)
print("== GSE104782 contexts EN")
for m in re.finditer(r".{40}GSE104782.{40}", te): print(" ", m.group(0).replace("\n"," "))
print("== GSE104782 contexts ZH")
for m in re.finditer(r".{40}GSE104782.{40}", tz): print(" ", m.group(0).replace("\n"," "))
print("== six-helix / hex")
for m in re.finditer(r".{60}(six-helix|six core helices|六跨膜|六条核心).{60}", te+tz): print(" ", m.group(0).replace("\n"," "))
print("== ref count")
se = next(i for i,p in enumerate(pe) if p.text.strip()=="References")
refs=[p.text for p in pe[se+1:] if re.match(r"^\d+\.\s", p.text.strip())]
print(" refs after heading:", len(refs), "first:", refs[0][:40], "last:", refs[-1][:40])
