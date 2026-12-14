"""Stage 35b: Table 3 replication column + caption/note."""
import os, copy
from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt

PKG = r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study\subpackage"  # placeholder
PKG = r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study\submission_package"
EN = os.path.join(PKG, "01_Manuscript", "Manuscript_EN_JTM_v18.docx")
ZH = os.path.join(PKG, "01_Manuscript", "Manuscript_ZH_v16.docx")

FDR = [None, "0.5668", "0.9662", "0.9662", "0.9662", "0.6145", "0.6145", "0.6145", "0.9662"]

def add_col(table, header, values):
    tbl = table._tbl
    # extend grid
    grid = tbl.tblGrid
    last_w = grid.findall(qn('w:gridCol'))[-1]
    newgrid = copy.deepcopy(last_w)
    grid.append(newgrid)
    for ri, row in enumerate(table.rows):
        tr = row._tr
        tc = copy.deepcopy(tr.findall(qn('w:tc'))[-1])
        # clear text
        for p in tc.findall(qn('w:p')):
            for r in p.findall(qn('w:r')):
                p.remove(r)
        tr.append(tc)
        cell = row.cells[-1]
        para = cell.paragraphs[0]
        run = para.add_run(header if ri == 0 else (values[ri] if values[ri] else "—"))
        run.font.size = Pt(7)
        if ri == 0:
            run.bold = True

def run_repl(p, old, new):
    if old in p.text:
        t = p.text.replace(old, new)
        runs = p.runs
        if not runs: return False
        runs[0].text = t
        for r in runs[1:]:
            r._element.getparent().remove(r._element)
        return True
    return False

for path, hdr, cap_old, cap_new, note_old, note_new in [
 (EN, "Rep_SMR_FDR (n = 40)",
  "Table 3. Nominal and borderline locus-level single-SNP cis-SMR and colocalization results. No test survived Benjamini–Hochberg correction across the 140 Stage 4 tests (SMR_FDR = 0.7493); Cond_PP.H4 is reported only when PP.H3 + PP.H4 ≥ 0.50.",
  "Table 3. Nominal and borderline locus-level single-SNP cis-SMR and colocalization results. Column SMR_FDR refers to the 140-test Stage 4 screen (Benjamini–Hochberg; minimum 0.7493, no test survived); Rep_SMR_FDR refers to the separate 40-test 5 × 5 eQTL × GWAS replication matrix (Table S18). Cond_PP.H4 is reported only when PP.H3 + PP.H4 ≥ 0.50.",
  "Note: All nominal/borderline Stage 4 SMR tests yielded SMR_FDR = 0.7493; Cond_PP.H4 is computed only when PP.H3 + PP.H4 ≥ 0.50 and is reported as NA otherwise. Locus-level regional association plots and tissue-by-tissue direction concordance are shown in Figure S2.",
  "Note: All nominal/borderline Stage 4 SMR tests yielded SMR_FDR = 0.7493 (140 tests), and Rep_SMR_FDR for the same contrasts in the independent 40-test replication matrix ranged from 0.5668 to 0.9854, so neither screen nor replication supported a locus-level claim. Cond_PP.H4 is computed only when PP.H3 + PP.H4 ≥ 0.50 and is reported as NA otherwise. Locus-level regional association plots and tissue-by-tissue direction concordance are shown in Figure S2."),
 (ZH, "Rep_SMR_FDR（n = 40）",
  "表 3. 名义显著及边缘显著的基因座水平单 SNP cis-SMR 与共定位结果。140 项第 4 阶段检验均未通过 Benjamini–Hochberg 校正（SMR_FDR = 0.7493）；仅当 PP.H3 + PP.H4 ≥ 0.50 时报告 Cond_PP.H4。",
  "表 3. 名义显著及边缘显著的基因座水平单 SNP cis-SMR 与共定位结果。SMR_FDR 列对应 140 项第 4 阶段筛查（Benjamini–Hochberg；最小 0.7493，无检验通过）；Rep_SMR_FDR 列对应独立的 40 项 5 × 5 eQTL × GWAS 重复矩阵（附表 S18）。仅当 PP.H3 + PP.H4 ≥ 0.50 时报告 Cond_PP.H4。",
  "注：所有名义/边缘显著的第 4 阶段 SMR 检验 SMR_FDR = 0.7493；仅当 PP.H3 + PP.H4 ≥ 0.50 时计算 Cond_PP.H4，否则记为 NA。基因座区域关联图与逐组织方向一致性见附图 S2。",
  "注：所有名义/边缘显著的第 4 阶段 SMR 检验 SMR_FDR = 0.7493（140 项）；同一批对比在独立的 40 项重复矩阵中的 Rep_SMR_FDR 为 0.5668–0.9854，故筛查与重复均不支持基因座水平结论。仅当 PP.H3 + PP.H4 ≥ 0.50 时计算 Cond_PP.H4，否则记为 NA。基因座区域关联图与逐组织方向一致性见附图 S2。"),
]:
    d = Document(path)
    t = d.tables[2]
    add_col(t, hdr, FDR)
    miss = []
    for old, new in [(cap_old, cap_new), (note_old, note_new)]:
        hit = False
        for p in d.paragraphs:
            if run_repl(p, old, new): hit = True
        if not hit: miss.append(old[:60])
    d.save(path)
    print(path.split("\\")[-1], "cols", len(t.columns), "miss", miss)
