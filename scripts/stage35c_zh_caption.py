import os
from docx import Document
ZH=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study\submission_package\01_Manuscript\Manuscript_ZH_v16.docx"
d=Document(ZH)
def run_repl(p, old, new):
    if old in p.text:
        t=p.text.replace(old,new); runs=p.runs
        if not runs: return False
        runs[0].text=t
        for r in runs[1:]: r._element.getparent().remove(r._element)
        return True
    return False
pairs=[
("表 3. 基因座水平名义及边缘显著单 SNP cis-SMR 与共定位结果。 第 4 阶段全部 140 项检验均未通过 Benjamini–Hochberg 多重检验校正（SMR_FDR = 0.7493）；仅当 PP.H3 + PP.H4 ≥ 0.50 时报告 Cond_PP.H4。",
 "表 3. 基因座水平名义及边缘显著单 SNP cis-SMR 与共定位结果。SMR_FDR 列对应第 4 阶段 140 项筛查（Benjamini–Hochberg；最小 0.7493，无检验通过）；Rep_SMR_FDR 列对应独立的 40 项 5 × 5 eQTL × GWAS 重复矩阵（附表 S18）。仅当 PP.H3 + PP.H4 ≥ 0.50 时报告 Cond_PP.H4。"),
("注： 第 4 阶段所有名义或边缘显著 SMR 检验的 SMR_FDR 均为 0.7493；仅当 PP.H3 + PP.H4 ≥ 0.50 时计算 Cond_PP.H4，否则记为 NA。基因座区域关联图及各组织方向一致性详见附图 S2。",
 "注： 第 4 阶段所有名义或边缘显著 SMR 检验的 SMR_FDR 均为 0.7493（140 项）；同一批对比在独立 40 项重复矩阵中的 Rep_SMR_FDR 为 0.5668–0.9854，故筛查与重复均不支持基因座水平结论。仅当 PP.H3 + PP.H4 ≥ 0.50 时计算 Cond_PP.H4，否则记为 NA。基因座区域关联图及各组织方向一致性详见附图 S2。"),
]
miss=[]
for old,new in pairs:
    hit=False
    for p in d.paragraphs:
        if run_repl(p,old,new): hit=True
    if not hit: miss.append(old[:50])
d.save(ZH); print("miss",miss)
