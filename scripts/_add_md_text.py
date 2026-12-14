
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
from docx.shared import Pt
from docx.oxml.ns import qn

def add_tail(p, text, ea=None):
    r = p.add_run(text)
    r.font.name = "Calibri"; r.font.size = Pt(10.5)
    if ea:
        r._element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:eastAsia"), ea)
    return r

EN_METHOD = (" As an independent donor-generalisation check, the processed 10-donor human OA cartilage cohort "
 "GSE104782 (10x Genomics; 160 cells per donor) was re-analysed with the same pipeline (log-normalisation, 2,000 HVGs, "
 "PCA, Harmony by donor, Leiden clustering and UMAP; stage9_multidonor_cartilage.py), yielding 1,597 chondrocytes from "
 "10 donors used solely to test whether SLC39A8 and NFIC expression is reproducible across donors (Figure S10).")
EN_RESULT = (" Donor generalisation was tested in an independent 10-donor cartilage cohort (GSE104782; 1,597 chondrocytes, "
 "160 per donor): SLC39A8 and NFIC were detected in chondrocytes from all ten donors (mean log-normalised expression "
 "0.35–0.53 and 0.29–0.54, respectively), and SLC39A8 correlated weakly and negatively with a chondrocyte catabolic score "
 "(Spearman ρ = −0.05; Figure S10), consistent with the transient-activation pattern of the single-donor trajectory rather "
 "than a donor-specific artefact.")
EN_LIM_OLD = "cartilage pseudotime and chondrocyte–synovium LR scores therefore constitute intra-patient and cross-compartmental hypotheses requiring multi-donor confirmation."
EN_LIM_NEW = "cartilage pseudotime and chondrocyte–synovium LR scores therefore constitute intra-patient and cross-compartmental hypotheses; we partially mitigated this by reproducing chondrocyte SLC39A8 and NFIC expression in an independent 10-donor cohort (GSE104782, 1,597 cells; Figure S10), although the pseudotime itself remains single-donor."

ZH_METHOD = (" 作为独立的供体泛化验证，采用同一流程重新分析了经处理的 10 例供体人 OA 软骨队列 GSE104782（10x Genomics，"
 "每供体 160 个细胞；log 归一化、2,000 个高变基因、PCA、按供体 Harmony、Leiden 聚类与 UMAP；stage9_multidonor_cartilage.py），"
 "获得 1,597 个软骨细胞，仅用于检验 SLC39A8 与 NFIC 表达能否跨供体重现（图 S10）。")
ZH_RESULT = (" 我们在一个独立的 10 供体软骨队列（GSE104782；1,597 个软骨细胞，每供体 160 个）中检验了供体泛化性："
 "SLC39A8 与 NFIC 在全部 10 例供体的软骨细胞中均可检出（平均 log 归一化表达分别为 0.35–0.53 与 0.29–0.54），"
 "且 SLC39A8 与软骨细胞分解代谢评分呈弱负相关（Spearman ρ = −0.05；图 S10），与单供体轨迹所见的短暂激活模式一致，"
 "而非供体特异性伪影。")
ZH_LIM_OLD = "因此软骨拟时序与软骨细胞–滑膜 LR 评分属于单患者内部与跨室的假设，尚需多供体验证。"
ZH_LIM_NEW = "因此软骨拟时序与软骨细胞–滑膜 LR 评分属于单患者内部与跨室的假设；我们通过在独立的 10 供体队列（GSE104782，1,597 个细胞；图 S10）中重现软骨细胞 SLC39A8/NFIC 表达部分缓解了这一局限，但拟时序本身仍来自单供体。"

for f, method, result, lim_old, lim_new, ea in [
    ("manuscript_polished_EN_v11.docx", EN_METHOD, EN_RESULT, EN_LIM_OLD, EN_LIM_NEW, None),
    ("submission_JTM/01_Manuscript_EN_JTM.docx", EN_METHOD, EN_RESULT, EN_LIM_OLD, EN_LIM_NEW, None),
    ("manuscript_polished_ZH_v9.docx", ZH_METHOD, ZH_RESULT, ZH_LIM_OLD, ZH_LIM_NEW, "Microsoft YaHei"),
    ("submission_JTM/01b_Manuscript_ZH.docx", ZH_METHOD, ZH_RESULT, ZH_LIM_OLD, ZH_LIM_NEW, "Microsoft YaHei"),
]:
    d = docx.Document(f)
    add_tail(d.paragraphs[32], method, ea)
    add_tail(d.paragraphs[65], result, ea)
    hit_lim = hit_geo = False
    for p in d.paragraphs:
        for r in p.runs:
            if lim_old in r.text:
                r.text = r.text.replace(lim_old, lim_new); hit_lim = True
            if "GSE152805, GSE104795" in r.text:
                r.text = r.text.replace("GSE152805, GSE104795", "GSE152805, GSE104782, GSE104795"); hit_geo = True
            if "GSE152805、GSE104795" in r.text:
                r.text = r.text.replace("GSE152805、GSE104795", "GSE152805、GSE104782、GSE104795"); hit_geo = True
    d.save(f)
    print(f, "lim:", hit_lim, "geo:", hit_geo)
