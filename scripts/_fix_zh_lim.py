
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx

ZH_OLD = "因此软骨细胞拟时序轨迹与“软骨细胞–滑膜”配体–受体评分属于患者内部及跨隔室假说，尚需多供体单细胞数据进一步确证。"
ZH_NEW = ("因此软骨细胞拟时序轨迹与“软骨细胞–滑膜”配体–受体评分属于患者内部及跨隔室假说；我们通过在独立的 10 供体队列"
"（GSE104782，1,597 个细胞；图 S10）中重现软骨细胞 SLC39A8/NFIC 表达部分缓解了这一局限，但拟时序本身仍来自单供体。")

for f, is_zh in [("manuscript_polished_EN_v11.docx", False), ("submission_JTM/01_Manuscript_EN_JTM.docx", False),
                 ("manuscript_polished_ZH_v9.docx", True), ("submission_JTM/01b_Manuscript_ZH.docx", True)]:
    d = docx.Document(f)
    lim = geo = False
    for p in d.paragraphs:
        for r in p.runs:
            if is_zh and ZH_OLD in r.text:
                r.text = r.text.replace(ZH_OLD, ZH_NEW); lim = True
            if r.text.strip() == "GSE104795":
                r.text = ("GSE104782、" + r.text) if is_zh else ("GSE104782, " + r.text)
                geo = True
    d.save(f)
    print(f, "lim", lim, "geo", geo)
