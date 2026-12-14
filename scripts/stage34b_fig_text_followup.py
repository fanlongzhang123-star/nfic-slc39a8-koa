import re, copy, os
from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
root=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study"; pkg=os.path.join(root,"submission_package")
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
EN=[("the upper HEXPH vestibule","the upper vestibule at the CDALHNFID region (residues 310–318)")]
ZH=[("锚定于 HEXPH 上前庭","锚定于前庭上部的 CDALHNFID 区段（310–318 位）"),
    ("与滑膜免疫特征（上块，n = 218）及软骨 ECM 基因（下块， n = 38）","与全部 11 项共享滑膜 ssGSEA 免疫特征（上块，n = 218）及 7 个软骨基因（含 TCF7L1，下块， n = 38）")]
for tag,fn,repls in [("EN","Manuscript_EN_JTM_v18.docx",EN),("ZH","Manuscript_ZH_v16.docx",ZH)]:
    path=os.path.join(pkg,"01_Manuscript",fn); d=Document(path); misses=[]
    for old,new in repls:
        hit=False
        for p in d.paragraphs:
            if replace_in_paragraph(p,old,new): hit=True; break
        if not hit: misses.append(old[:80])
    d.save(path); print(tag,"misses",misses)
# external ZH legend
fp=os.path.join(pkg,"04_Documents","Figure_Legends_ZH.txt"); s=open(fp,encoding="utf-8",errors="ignore").read()
repls=[("与滑膜免疫特征（上块，n = 218）及软骨 ECM 基因（下块，\nn = 38）","与全部 11 项共享滑膜 ssGSEA 免疫特征（上块，n = 218）及 7 个软骨基因（含 TCF7L1，下块，\nn = 38）"),
("(D) 单细胞内的\n细胞类型对比；","(D) 细胞水平的谱系内对比（供体水平敏感性效能不足；附表 S27）；"),
("*P<0.05，双侧 Mann-Whitney U）。","*P<0.05，细胞水平双侧 Mann-Whitney U）。"),
("各配体与十个经典孔道残基","各配体与十二个孔道残基")]
for old,new in repls:
    print("ZH legend hit", old[:25], old in s); s=s.replace(old,new)
open(fp,"w",encoding="utf-8").write(s)
