
import os, shutil
import docx
from docx.shared import Mm

p_doc = 'submission_package/03_Supplementary/Supplementary_Information.docx'
shutil.copy2(p_doc, p_doc.replace('.docx', '_preS14_backup.docx'))
d = docx.Document(p_doc)
ps = d.paragraphs
idx = next(i for i, p in enumerate(ps) if p.text.strip().startswith('3. Comprehensive Guide'))
print("anchor", idx, ps[idx].text[:40])
# style references
t13 = ps[idx - 3]; c13 = ps[idx - 1]
print("title style", t13.style.name, "| caption style", c13.style.name)
anchor = ps[idx]
t = anchor.insert_paragraph_before("Supplementary Figure S14")
t.style = t13.style
for r in t.runs:
    r.bold = True
pimg = anchor.insert_paragraph_before("")
pimg.alignment = c13.alignment
pimg.add_run().add_picture('submission_package/02_Figures/FigureS14_SHAP_LASSO.png', width=Mm(120))
cap = ("Figure S14. Model attribution of the core-hub classifier. SHAP summary (beeswarm) for the "
       "L1-regularised logistic model fitted to the 289-gene candidate set (penalty chosen by 10-fold "
       "cross-validated AUC on the discovery cohort only; 192 samples, 164 RA-like and 28 normal; "
       "14 non-zero features). Each point is one sample, colour is the standardised feature value and "
       "the right-hand bars are mean |SHAP| across samples. NFIC receives a zero coefficient in this "
       "model and enters the argument through the regulon layer shown in Figure 2C.")
c = anchor.insert_paragraph_before(cap)
c.style = c13.style
d.save(p_doc)
d2 = docx.Document(p_doc)
print("paras", len(d2.paragraphs), "images", len(d2.inline_shapes))
for i in range(97, 106):
    print(i, '|', d2.paragraphs[i].text[:90])
