
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document("manuscript_polished_ZH_v9.docx")
print("ZH [131]:", d.paragraphs[131].text[:500])
for i,p in enumerate(d.paragraphs):
    if "GSE152805" in p.text and "GSE104795" in p.text and len(p.text) > 200:
        print("\nZH geo para", i, "runs:", [r.text[:30] for r in p.runs[:12]])
        break
e = docx.Document("manuscript_polished_EN_v11.docx")
for i,p in enumerate(e.paragraphs):
    if "GSE152805" in p.text and "GSE104795" in p.text and len(p.text) > 200:
        print("\nEN geo para", i, "runs:", [r.text[:40] for r in p.runs[:14]])
        break
print("\nEN [131]:", e.paragraphs[131].text[-300:])
print("\nEN [65] tail:", e.paragraphs[65].text[-260:])
