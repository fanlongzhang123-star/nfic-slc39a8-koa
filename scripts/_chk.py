
import re, glob, os
import docx
for path in ['submission_package/01_Manuscript/Manuscript_EN_JTM_v18.docx',
             'submission_package/01_Manuscript/Manuscript_ZH_v16.docx']:
    d = docx.Document(path)
    hits = [p.text for p in d.paragraphs if 'Shapley' in p.text or 'Shapley 值' in p.text or 'S14' in p.text]
    print("==", os.path.basename(path), len(hits))
    for h in hits[:3]:
        print("  ", h[-220:])
print("copies:", [p for p in glob.glob('*.docx') + glob.glob('_versions/*.docx') if 'Manuscript' in p][:10])
