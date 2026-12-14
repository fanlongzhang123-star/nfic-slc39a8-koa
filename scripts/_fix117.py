
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
PAIRS_EN = [("Both trajectories are shown in Figure 3D.", "Both trajectories are shown in Figure 3D,E.")]
PAIRS_ZH = [("两条轨迹均展示于图 3D。", "两条轨迹均展示于图 3D、E。")]
for f, pairs in [("manuscript_polished_EN_v11.docx", PAIRS_EN), ("submission_JTM/01_Manuscript_EN_JTM.docx", PAIRS_EN),
                 ("manuscript_polished_ZH_v9.docx", PAIRS_ZH), ("submission_JTM/01b_Manuscript_ZH.docx", PAIRS_ZH)]:
    d = docx.Document(f); ok = False
    for p in d.paragraphs:
        for r in p.runs:
            for a, b in pairs:
                if a in r.text:
                    r.text = r.text.replace(a, b); ok = True
    d.save(f)
    v = docx.Document(f)
    print(f, "| fixed", ok, "| paras", len(v.paragraphs), "| shapes", len(v.inline_shapes), "| tables", len(v.tables))
