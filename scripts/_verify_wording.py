
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx, re
for f in ["manuscript_polished_EN_v11.docx","manuscript_polished_ZH_v9.docx"]:
    d = docx.Document(f)
    print("\n###", f)
    for i,p in enumerate(d.paragraphs):
        t = p.text
        if "mouth of the vestibule" in t or "前庭口部" in t:
            for m in re.finditer(r".{60}(?:mouth of the vestibule|前庭口部).{60}", t):
                print(f"  [{i}] ...{m.group(0)}...")
    # leftover check
    left = [i for i,p in enumerate(d.paragraphs) if "entrance to the vestibule" in p.text or "the entrance is governed" in p.text or "前庭入口" in p.text]
    print("  leftovers:", left)
