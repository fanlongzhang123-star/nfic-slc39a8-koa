import os, copy
from docx import Document
PKG=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study\submission_package"
EN=os.path.join(PKG,"01_Manuscript","Manuscript_EN_JTM_v18.docx")
ZH=os.path.join(PKG,"01_Manuscript","Manuscript_ZH_v16.docx")

def run_repl(p, old, new):
    if old in p.text:
        t=p.text.replace(old,new); runs=p.runs
        if not runs: return False
        runs[0].text=t
        for r in runs[1:]: r._element.getparent().remove(r._element)
        return True
    return False

# EN
d=Document(EN); ps=d.paragraphs
# 1) remove PXD014666 sentence
old_sent="In OA cartilage proteomes (PXD014666; 103 patients) NFIC was recovered at high confidence (12 unique peptides, 33.7% coverage), whereas SLC39A8 was represented by a single peptide at 1.5% coverage (low confidence). "
hit=[run_repl(p,old_sent,"") for p in ps if old_sent in p.text]
print("EN PXD014666 sentence", bool(any(hit)))
# 2) data availability paragraph
p157=ps[157]; t=p157.text
nt=t.replace("PXD062696, PXD014666","PXD062696")
nt=nt.replace("generate_manuscript_figures.py, generate_supplementary_figures.py and build_supplementary_tables.py",
              "final_figures/ (make_fig1_fig5.py, make_fig2.py, make_fig3.py, make_fig4.py, make_fig6.py, make_fig7.py, make_graphical_abstract.py, make_supp_s11_s14.py, nature_style.py) and build_supplementary_tables.py")
nt=nt.replace("stage1_preprocess.py through stage21_external_immune_coupling.py","stage1_preprocess.py through stage36b_wc_readme.py")
nt=nt.replace("results/","results_summary/")
nt=nt.replace("results_summary/ (including results_summary/stage5/external_immune_coupling_tests.csv,",
              "results_summary/ (including results_summary/added_evidence/continuous_immune_score_meta.csv, results_summary/added_evidence/donor_level_scrna_tests.csv, results_summary/hardening/_pg_matrix.tsv, results_summary/hardening/protein_spatial_PXD062696.csv, results_summary/stage5/external_immune_coupling_tests.csv,")
print("EN DA changed", nt!=t)
run_repl(p157,t,nt)
# 3) insert proteomics methods before 2.5
anchor=None
for p in ps:
    if p.text.strip().startswith("2.5 Bidirectional Mendelian Randomization"):
        anchor=p; break
print("anchor EN", anchor is not None)
head=d.add_paragraph("2.4.1 Spatial DIA Proteomics of Human RA Synovium (PXD062696)")
# copy style/font from anchor heading
if anchor is not None and anchor.runs:
    head.style=anchor.style
    for r in head.runs: r.font.size=anchor.runs[0].font.size; r.bold=anchor.runs[0].bold
body=d.add_paragraph("The public DIA-NN protein-group intensity matrix (PXD062696; 24 laser-capture-microdissected RA synovial sections with paired lining and sublining from 9 patients) was analysed without re-quantification. Protein-group intensities were mapped to gene symbols, log2-transformed, and paired by patient and layer. NFIC and S100A9 were compared between paired layers by two-sided paired t-tests; other candidate proteins are summarised as the number of sections with quantification (Figure S11; results_summary/hardening/protein_spatial_PXD062696.csv). The independent soluble OA cartilage proteome PXD014666 was not re-analysed in this version and is not used for any quantitative claim.")
# move head/body before anchor
if anchor is not None:
    anchor.insert_paragraph_before  # noop
    # add_paragraph appended to end; move elements
    anchor._p.addprevious(head._p)
    anchor._p.addprevious(body._p)
d.save(EN)

# ZH
d=Document(ZH); ps=d.paragraphs
old_sent="在 OA 软骨蛋白质组（PXD014666；103 例）中，NFIC 以高置信度被检出（12 条唯一肽段，覆盖度 33.7%），而 SLC39A8 仅由 1 条肽段支持（覆盖度 1.5%，低置信）。"
hit=[run_repl(p,old_sent,"") for p in ps if old_sent in p.text]
print("ZH PXD014666 sentence", bool(any(hit)))
p157=ps[157]; t=p157.text
nt=t.replace("PRIDE（PXD062696、PXD014666）","PRIDE（PXD062696）")
nt=nt.replace("generate_manuscript_figures.py、generate_supplementary_figures.py 与 build_supplementary_tables.py",
              "final_figures/（make_fig1_fig5.py、make_fig2.py、make_fig3.py、make_fig4.py、make_fig6.py、make_fig7.py、make_graphical_abstract.py、make_supp_s11_s14.py、nature_style.py）与 build_supplementary_tables.py")
nt=nt.replace("stage1_preprocess.py 至 stage21_external_immune_coupling.py","stage1_preprocess.py 至 stage36b_wc_readme.py")
nt=nt.replace("results/","results_summary/")
nt=nt.replace("results_summary/（包括 results_summary/stage5/external_immune_coupling_tests.csv、",
              "results_summary/（包括 results_summary/added_evidence/continuous_immune_score_meta.csv、results_summary/added_evidence/donor_level_scrna_tests.csv、results_summary/hardening/_pg_matrix.tsv、results_summary/hardening/protein_spatial_PXD062696.csv、results_summary/stage5/external_immune_coupling_tests.csv、")
print("ZH DA changed", nt!=t)
run_repl(p157,t,nt)
anchor=None
for p in ps:
    if p.text.strip().startswith("2.5 双向"):
        anchor=p; break
print("anchor ZH", anchor is not None)
head=d.add_paragraph("2.4.1 人 RA 滑膜空间 DIA 蛋白质组（PXD062696）")
if anchor is not None and anchor.runs:
    head.style=anchor.style
    for r in head.runs: r.font.size=anchor.runs[0].font.size; r.bold=anchor.runs[0].bold
body=d.add_paragraph("使用公开的 DIA-NN 蛋白组强度矩阵（PXD062696；9 例 RA 患者衬里层与衬里下层配对的 24 张激光显微切割切片），未重新定量。蛋白组强度映射至基因符号、log2 转换后按患者与层次配对。NFIC 与 S100A9 采用双侧配对 t 检验；其余候选蛋白按可定量切片数汇总（附图 S11；results_summary/hardening/protein_spatial_PXD062696.csv）。独立可溶性 OA 软骨蛋白质组 PXD014666 在本版本中未重新分析，不用于任何定量结论。")
if anchor is not None:
    anchor._p.addprevious(head._p)
    anchor._p.addprevious(body._p)
d.save(ZH)
print("done")
