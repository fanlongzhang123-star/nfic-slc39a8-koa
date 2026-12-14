
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
def show(path, needles):
    d = docx.Document(path)
    for i,p in enumerate(d.paragraphs):
        t = p.text
        for n in needles:
            if n in t:
                print(f"\n--- {path} para[{i}] needle={n!r}")
                for j,r in enumerate(p.runs):
                    if n.split()[0] in r.text or "entrance" in r.text or "入口" in r.text:
                        print(f"   run[{j}] {r.text!r}")
show("manuscript_polished_EN_v11.docx", ["entrance to the vestibule", "the entrance is governed"])
show("manuscript_polished_ZH_v9.docx", ["入口"])
