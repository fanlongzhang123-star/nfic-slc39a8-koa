"""Stage 33c: insert continuous-score meta-analysis and donor-level results; cite S26/S27."""
import re, copy, shutil, os
from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
ROOT=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study"; PKG=os.path.join(ROOT,"submission_package","01_Manuscript")
terms=sorted(["NFIC","SLC39A8","Slc39a8","Nfic","MMP3","Mmp3","MMP13","Mmp13","ADAMTS5","Adamts5","SOX9","Sox9","TCF7L1","Tcf7l1","COL2A1","Col2a1","ACAN","Acan","S100A9","S100a9","TLR4","Tlr4","ZIP8","Zip8"],key=len,reverse=True)
gene_re=re.compile(r"(?i)\b("+"|".join(re.escape(g) for g in terms)+r")\b")
def make_run(text,rpr,italic=None):
    r=OxmlElement("w:r")
    if rpr is not None:
        rpr2=copy.deepcopy(rpr)
        for tag in ("w:i","w:iCs"):
            for el in rpr2.findall(qn(tag)): rpr2.remove(el)
        if italic: rpr2.append(OxmlElement("w:i"))
        r.append(rpr2)
    t=OxmlElement("w:t"); t.set(qn("xml:space"),"preserve"); t.text=text; r.append(t); return r
def replace_in_paragraph(p,old,new):
    runs=p.runs
    if not runs: return False
    full="".join(r.text for r in runs)
    if old not in full: return False
    start=full.find(old); end=start+len(old); pos=0; spans=[]
    for i,r in enumerate(runs):
        rs=pos; re_=pos+len(r.text); spans.append((rs,re_)); pos=re_
    si=next(i for i,(a,b) in enumerate(spans) if a<=start<b or (a==b==start))
    ei=next(i for i,(a,b) in enumerate(spans) if a<end<=b or (a==b==end))
    so=start-spans[si][0]; eo=end-spans[ei][0]
    prefix=runs[si].text[:so]; suffix=runs[ei].text[eo:]; base=runs[si]._element.rPr
    elems=[]
    if prefix: elems.append(make_run(prefix,runs[si]._element.rPr,italic=(runs[si].italic is True)))
    last=0
    for m in gene_re.finditer(new):
        if m.start()>last: elems.append(make_run(new[last:m.start()],base,italic=False))
        elems.append(make_run(m.group(0),base,italic=True)); last=m.end()
    if last<len(new): elems.append(make_run(new[last:],base,italic=False))
    if suffix: elems.append(make_run(suffix,runs[ei]._element.rPr,italic=(runs[ei].italic is True)))
    anchor=runs[si]._element
    for el in elems: anchor.addprevious(el)
    for i in range(si,ei+1):
        el=runs[i]._element; el.getparent().remove(el)
    return True

EN=[
("SLC39A8 r = +0.262, P = 0.31). Within independent GSE114007",
 "SLC39A8 r = +0.262, P = 0.31). A random-effects meta-analysis across the four independent cohorts (n = 63, 218, 23 and 17) yielded pooled r = −0.611 (95% CI −0.700 to −0.502, P = 1.05 × 10-18, I² = 26.5%) for NFIC and +0.612 (95% CI 0.285 to 0.812, P = 8.67 × 10-4, I² = 88.0%) for SLC39A8 (Table S26); within the 20 discovery microarray OA samples alone, however, the continuous-score correlations were not significant (NFIC r = −0.354, P = 0.126; SLC39A8 r = +0.302, P = 0.196). Within independent GSE114007"),
("a donor-level sensitivity analysis of the same five donors showed direction consistency for FLS NFIC and macrophage SLC39A8/S100A9 but was underpowered, whereas T-cell NFIC was not consistent.",
 "a donor-level sensitivity analysis of the same five donors showed complete donor separation for FLS NFIC (donor AUC = 0, exact permutation P = 0.1, the minimum attainable with 2 vs 3 donors) and macrophage SLC39A8/S100A9 (donor AUC = 1, P = 0.1), whereas T-cell NFIC was not donor-consistent (donor AUC = 0.17, P = 0.6; Table S27)."),
]
ZH=[
("中均得到独立复现。尤为重要的是",
 "中均得到独立复现。对 4 个独立队列（n = 63、218、23、17）的随机效应 meta 分析显示，NFIC pooled r = −0.611（95% CI −0.700 至 −0.502，P = 1.05 × 10-18，I² = 26.5%），SLC39A8 pooled r = +0.612（95% CI 0.285 至 0.812，P = 8.67 × 10-4，I² = 88.0%）（附表 S26）；然而，在 20 例发现期芯片 OA 样本内部，连续评分相关性未达显著（NFIC r = −0.354，P = 0.126；SLC39A8 r = +0.302，P = 0.196）。尤为重要的是"),
("对同一 5 名供体的供体水平敏感性分析显示，FLS NFIC 与巨噬细胞 SLC39A8/S100A9 方向一致但统计效能不足，T 细胞 NFIC 则不一致。",
 "对同一 5 名供体的供体水平敏感性分析显示，FLS NFIC 达到完全供体分离（donor AUC = 0，exact permutation P = 0.1，为 2 vs 3 供体的最小可能值），巨噬细胞 SLC39A8/S100A9 亦完全分离（donor AUC = 1，P = 0.1）；T 细胞 NFIC 则不一致（donor AUC = 0.17，P = 0.6）（附表 S27）。"),
]
for tag,fn,repls in [("EN","Manuscript_EN_JTM_v18.docx",EN),("ZH","Manuscript_ZH_v16.docx",ZH)]:
    path=os.path.join(PKG,fn); shutil.copy2(path,os.path.join(ROOT,"_versions",fn.replace(".docx","_pre_stage33c.docx")))
    d=Document(path); misses=[]
    for old,new in repls:
        hit=False
        for p in d.paragraphs:
            if replace_in_paragraph(p,old,new): hit=True; break
        if not hit: misses.append(old[:80])
    d.save(path); print(tag,"unmatched",misses)
