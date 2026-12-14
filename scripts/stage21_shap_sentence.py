
import re, shutil
import docx

def replace_in_para(p, old, new):
    for r in p.runs:
        if old in r.text:
            r.text = r.text.replace(old, new)
            return True
    if old in p.text:
        t = p.text.replace(old, new)
        for r in p.runs[1:]:
            r._element.getparent().remove(r._element)
        p.runs[0].text = t
        return True
    return False

EN = 'submission_package/01_Manuscript/Manuscript_EN_JTM_v18.docx'
ZH = 'submission_package/01_Manuscript/Manuscript_ZH_v16.docx'
shutil.copy2(EN, EN.replace('.docx', '_preSHAP_backup.docx'))
shutil.copy2(ZH, ZH.replace('.docx', '_preSHAP_backup.docx'))

en_sent = (" Shapley values for the fitted L1 model were then computed exactly as the product of each "
           "coefficient and its centred, standardised feature value, and are summarised in Supplementary Figure S14.")
zh_sent = "对拟合的 L1 模型按“系数×中心化标准化特征值”精确计算 Shapley 值，结果汇总于补充图 S14。"

d = docx.Document(EN)
ps = d.paragraphs
# 1) methods sentence
done = False
for p in ps:
    if 'four complementary algorithms underwent 10-fold stratified cross-validation' in p.text:
        p.add_run(en_sent); done = True; break
print("EN methods sentence added:", done)
# 2) title page
for p in ps[:12]:
    if 'Word count (main text)' in p.text:
        print("before:", p.text[:120])
        replace_in_para(p, '12,369', '12,399')
        replace_in_para(p, 'S1–S13', 'S1–S14')
        print("after :", p.text[:120])
d.save(EN)

d = docx.Document(ZH)
ps = d.paragraphs
done = False
for p in ps:
    if 'stage3_bulk_screening.py' in p.text and ('RRA' in p.text or '四种' in p.text):
        p.add_run(zh_sent); done = True; break
print("ZH methods sentence added:", done)
for p in ps[:12]:
    if '正文词数' in p.text:
        print("before:", p.text[:130])
        replace_in_para(p, '12,369', '12,399')
        replace_in_para(p, 'S1–S13', 'S1–S14')
        print("after :", p.text[:130])
d.save(ZH)

SUP = 'submission_package/03_Supplementary/Supplementary_Information.docx'
d = docx.Document(SUP)
for p in d.paragraphs[:12]:
    if 'Supplementary Figures' in p.text:
        print("SUP before:", p.text[:90])
        replace_in_para(p, 'S1–S13', 'S1–S14')
        print("SUP after :", p.text[:90])
d.save(SUP)
print("saved")
