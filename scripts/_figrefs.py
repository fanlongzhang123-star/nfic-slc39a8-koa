
import sys, re
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document("manuscript_polished_EN_v11.docx")
pat = re.compile(r"(Figure\s*S?\d+[A-Za-z]?(?:\s*[–-]\s*[A-Z])?)")
for i,p in enumerate(d.paragraphs):
    t = p.text
    ms = pat.findall(t)
    if ms and i < 137:
        print(f"[{i}] {sorted(set(ms))} :: {t[:120]}")
