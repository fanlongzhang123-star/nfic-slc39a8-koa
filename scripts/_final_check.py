
import sys, hashlib
sys.stdout.reconfigure(encoding="utf-8")
import docx
pairs = [("manuscript_polished_EN_v11.docx","submission_JTM/01_Manuscript_EN_JTM.docx"),
         ("manuscript_polished_ZH_v9.docx","submission_JTM/01b_Manuscript_ZH.docx")]
for a,b in pairs:
    ha=hashlib.sha256(open(a,'rb').read()).hexdigest(); hb=hashlib.sha256(open(b,'rb').read()).hexdigest()
    print(a.split('/')[-1], "==", b.split('/')[-1], "SAME" if ha==hb else "DIFF")
for f in ["manuscript_polished_EN_v11.docx","manuscript_polished_ZH_v9.docx"]:
    d = docx.Document(f)
    print("\n###", f, "paras", len(d.paragraphs))
    print("  cap:", d.paragraphs[3].text[:300])
    print("  shape cm:", round(d.inline_shapes[0].width.cm,2), round(d.inline_shapes[0].height.cm,2))
    print("  [4]:", d.paragraphs[4].text)
