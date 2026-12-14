
import re
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx")
ps = d.paragraphs
END = next(i for i,p in enumerate(ps) if p.text.strip()=="References")
tokens = re.compile(r"\[(\d[\d,\-]*)\]")
def expand(tok):
    out=[]
    for part in tok.split(","):
        part=part.strip()
        if not part: continue
        if "-" in part:
            bits=[b for b in part.split("-") if b.isdigit()]
            if len(bits)>=2: out.extend(range(int(bits[0]), int(bits[-1])+1))
            elif bits: out.append(int(bits[0]))
        elif part.isdigit(): out.append(int(part))
    return out
present=set(); odd=[]
for i in range(END):
    for m in tokens.finditer(ps[i].text):
        nums=expand(m.group(1))
        if len(m.group(1))>2 and set(nums)=={0}:
            continue
        if 0 in nums: odd.append((i,m.group(0))); continue
        present.update(nums)
print("present numbers:", sorted(present))
print("missing 1-54:", [n for n in range(1,55) if n not in present])
print("odd tokens:", odd[:5])
