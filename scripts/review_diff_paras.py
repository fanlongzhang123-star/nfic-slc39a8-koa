
import sys, json, difflib
from docx import Document

def paras(path):
    d = Document(path)
    return [p.text for p in d.paragraphs]

a = paras(sys.argv[1]); b = paras(sys.argv[2])
print("A paras", len(a), "B paras", len(b))
sm = difflib.SequenceMatcher(a=a, b=b, autojunk=False)
for tag, i1, i2, j1, j2 in sm.get_opcodes():
    if tag == "equal":
        continue
    print("=" * 80)
    print(f"[{tag}] A[{i1}:{i2}] B[{j1}:{j2}]")
    for x in a[i1:i2]:
        print("  - " + x[:600].replace("\n", " "))
    for y in b[j1:j2]:
        print("  + " + y[:600].replace("\n", " "))
