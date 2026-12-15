import os, copy, shutil, re
from docx import Document
from docx.text.paragraph import Paragraph
from docx.oxml.ns import qn
ROOT=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study"; PKG=os.path.join(ROOT,"submission_package"); V=os.path.join(ROOT,"_versions")
EN=os.path.join(PKG,"01_Manuscript","Manuscript_EN_JTM_v19.docx"); ZH=os.path.join(PKG,"01_Manuscript","Manuscript_ZH_v17.docx")
shutil.copy2(EN,os.path.join(V,"Manuscript_EN_JTM_v19_pre_LDSC.docx")); shutil.copy2(ZH,os.path.join(V,"Manuscript_ZH_v17_pre_LDSC.docx"))

def repl(p,old,new,label=""):
    text="".join(r.text for r in p.runs)
    if old not in text:
        print("UNMATCHED",label or old[:60]); return False
    idx=text.find(old)
    # map char positions to runs
    pos=0; bounds=[]
    for r in p.runs:
        bounds.append((pos,pos+len(r.text),r)); pos+=len(r.text)
    start_i=end_i=None; so=eo=None
    for i,(a,b,r) in enumerate(bounds):
        if start_i is None and a<=idx<b: start_i=i; so=idx-a
        if a<idx+len(old)<=b: end_i=i; eo=idx+len(old)-a; break
    if start_i is None or end_i is None:
        print("RANGEERR",label); return False
    sr=bounds[start_i][2]; er=bounds[end_i][2]
    tail=er.text[eo:]
    if start_i==end_i:
        sr.text=sr.text[:so]+new+sr.text[so+len(old):]
    else:
        sr.text=sr.text[:so]+new+tail
        for i in range(start_i+1,end_i+1):
            r=bounds[i][2]; r._element.getparent().remove(r._element)
    return True

def insert_after(anchor, text):
    newp=anchor._parent.add_paragraph()
    # copy pPr from anchor
    if anchor._p.pPr is not None:
        newp._p.insert(0, copy.deepcopy(anchor._p.pPr))
    run=newp.add_run(text)
    # copy first run font properties if available
    try:
        rpr=anchor.runs[0]._r.rPr
        if rpr is not None: run._r.insert(0, copy.deepcopy(rpr))
    except Exception: pass
    anchor._p.addnext(newp._p)
    return newp

# ---------------- EN ----------------
d=Document(EN); ps=d.paragraphs
repl(ps[8],"shared polygenic architecture was not directly tested","LDSC showed a small positive genome-wide genetic correlation (rg = 0.058, P = 0.015)")
repl(ps[15],"shared polygenicity was not tested","LDSC showed a small positive genome-wide genetic correlation (rg = 0.058, P = 0.015)")
repl(ps[17],"did not test shared polygenicity","LDSC showed only a small positive genetic correlation (rg = 0.058, P = 0.015)")
repl(ps[76],"Asymmetric Bidirectional MR and Exploratory cis-SMR","Asymmetric Bidirectional MR, Small Shared Polygenic Correlation, and Exploratory cis-SMR")
repl(ps[78],"these MR estimates do not test shared polygenic architecture, which was therefore examined by LDSC,","these MR estimates do not test shared polygenic architecture, which was therefore examined by LDSC,") if False else None
repl(ps[78],"shared polygenic architecture was not tested and cannot be excluded by these MR estimates,","these MR estimates do not test shared polygenic architecture, which was therefore examined by LDSC,")
# append LDSC result to paragraph 78
ps[78].add_run(" Genome-wide LDSC on the same primary GWAS pair detected a small positive genetic correlation (rg = 0.058, SE = 0.024, P = 0.015; h2_RA = 0.189, h2_KOA = 0.073; cross-trait intercept 0.024, SE 0.0055); excluding the MHC region gave a similar estimate (rg = 0.056, P = 0.021).")
repl(ps[131],"Conceptually, independent of any shared systemic polygenic architecture, secondary KOA in inflamed joints appears to be triggered","Conceptually, the small shared polygenic component (rg = 0.058) is unlikely to explain the synovial switch; secondary KOA in inflamed joints appears to be triggered")
# Data availability
for p in ps:
    if p.text.startswith("All public transcriptomic") and "v1.0.0" in p.text:
        t=p.text; i=t.find(" The v1.0.0 release"); j=t.find(" Molecular-dynamics trajectories")
        if i<0: i=t.find("The v1.0.0 release")
        if j<0: j=t.find("Molecular-dynamics trajectories")
        old=t[i:j].strip(); new="Analysis pipelines, munged LDSC summary statistics and derived summary tables are available at https://github.com/fanlongzhang123-star/nfic-slc39a8-koa; the v1.0.0 release is archived on Zenodo (DOI: 10.5281/zenodo.25160792). The final figure scripts and Supplementary Tables S1–S27 are provided in the submission package."
        repl(p,old,new,"EN DA")
        break
# Methods insert after paragraph 47
methods="Genome-wide genetic correlation was estimated with LDSC v2.0.0 using 1000 Genomes European LD scores and HapMap3 SNPs. RA used an effective sample size of 68,838. Because the KOA harmonized file contained multiple cohort-level rows per variant, the row with the largest effective sample size was retained for each HapMap3 SNP and its standard error was derived from the reported 95% confidence interval. The cross-trait intercept was estimated to account for sample overlap; a sensitivity analysis excluded the MHC (chr6:25–35 Mb)."
md=insert_after(ps[47],methods)
# Table 6 insert row after row 7
tbl=d.tables[5]; tr=tbl.rows[7]._tr; new=copy.deepcopy(tr); tr.addnext(new); row=tbl.rows[8]
texts=["LDSC genetic correlation (RA vs KOA)","HapMap3, cross-trait intercept; MHC sensitivity","rg 0.058 (SE 0.024), P = 0.015; excluding MHC rg 0.056, P = 0.021","Small shared component; does not explain local switch"]
for cell,text in zip(row.cells,texts):
    p=cell.paragraphs[0]
    if p.runs:
        p.runs[0].text=text
        for r in p.runs[1:]: r._element.getparent().remove(r._element)
    else: p.add_run(text)
d.save(EN); print("EN saved")

# ---------------- ZH ----------------
d=Document(ZH); ps=d.paragraphs
repl(ps[8],"未直接检验共享多基因结构","LDSC 显示全基因组遗传相关仅为弱正值（rg = 0.058，P = 0.015）")
repl(ps[15],"未检验共享多基因结构","LDSC 显示全基因组遗传相关仅为弱正值（rg = 0.058，P = 0.015）")
repl(ps[17],"且未检验共享多基因结构","LDSC 仅显示弱正遗传相关（rg = 0.058，P = 0.015）")
repl(ps[76],"非对称双向 MR 与探索性 cis-SMR","非对称双向 MR、弱共享多基因相关与探索性 cis-SMR")
repl(ps[78],"共享多基因结构未检验，不能据此排除；","这些 MR 估计并不检验共享多基因结构，故另行以 LDSC 评估；")
ps[78].add_run("同一对主要 GWAS 的全基因组 LDSC 检出弱正遗传相关（rg = 0.058，SE = 0.024，P = 0.015；h2_RA = 0.189，h2_KOA = 0.073；跨性状截距 0.024，SE 0.0055）；排除 MHC 区域后结果相似（rg = 0.056，P = 0.021）。")
repl(ps[131],"从概念上看，在不能排除共享系统性多基因结构的前提下，慢性炎症关节中继发的 KOA 更可能是","从概念上看，虽存在弱共享多基因成分（rg = 0.058），但其不足以解释滑膜转换；慢性炎症关节中继发的 KOA 更可能是")
for p in ps:
    if p.text.startswith("本研究分析的全部公开转录组") and "v1.0.0" in p.text:
        t=p.text; i=t.find(" v1.0.0 版"); j=t.find(" 分子动力学轨迹")
        old=t[i:j].strip(); new="分析流程、已整理的 LDSC 汇总统计及派生汇总表可从 https://github.com/fanlongzhang123-star/nfic-slc39a8-koa 获取；v1.0.0 版本归档于 Zenodo（DOI: 10.5281/zenodo.25160792）。最终出图脚本与附表 S1–S27 随本投稿包提供。"
        repl(p,old,new,"ZH DA")
        break
methods_zh="采用 LDSC v2.0.0、1000 Genomes 欧洲人群 LD scores 与 HapMap3 SNPs 估计全基因组遗传相关。RA 使用 68,838 的有效样本量。KOA 的 harmonized 文件每个变异包含多个队列行，因此对每个 HapMap3 SNP 保留有效样本量最大的一行，并由报告的 95% 置信区间反推标准误。跨性状截距自由估计以考虑样本重叠；另在排除 MHC（chr6:25–35 Mb）后复算敏感性。"
insert_after(ps[47],methods_zh)
tbl=d.tables[5]; tr=tbl.rows[7]._tr; new=copy.deepcopy(tr); tr.addnext(new); row=tbl.rows[8]
texts=["LDSC 遗传相关（RA 对 KOA）","HapMap3、跨性状截距；MHC 敏感性","rg 0.058（SE 0.024），P = 0.015；排除 MHC 后 rg 0.056，P = 0.021","弱共享成分；不足以解释局部转换"]
for cell,text in zip(row.cells,texts):
    p=cell.paragraphs[0]
    if p.runs:
        p.runs[0].text=text
        for r in p.runs[1:]: r._element.getparent().remove(r._element)
    else: p.add_run(text)
d.save(ZH); print("ZH saved")
