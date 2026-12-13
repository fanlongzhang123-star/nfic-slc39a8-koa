
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
from docx import Document
from docx.shared import Cm, Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn

EN_CAP = ("Graphical abstract. (1) The synovial inflammation switch: chronic inflammation converts "
"low-inflammation KOA into an RA-like, high-inflammation synovial state; forward Mendelian randomization "
"found no effect of RA liability on primary KOA (OR = 1.007, P = 0.50), pointing to a local "
"synovial-to-cartilage circuit rather than shared polygenic susceptibility. (2) Two parallel effector arms downstream of IL-1\u03b2 in chondrocytes: loss "
"of the protective transcription factor NFIC accompanies collapse of the SOX9/TCF7L1 chondrogenic programme, "
"whereas SLC39A8 (ZIP8) induction raises intracellular Zn2+ and drives MMP3, MMP13 and ADAMTS5 with repression "
"of COL2A1 and ACAN, both arms converging on cartilage ECM breakdown. (3) Dual-target gate occupancy: the "
"intrinsically disordered SLC39A8 224\u2013296 gate is the druggable site; among the three simulated candidates "
"only Tasquinimod holds the gate closest to the pore (\u22652 canonical contacts in 38%/16% of frames), Meloxicam "
"binds without retaining pore contact, and Deferasirox is the most favourable energetic partner yet sits farthest. "
"Tasquinimod additionally blocks macrophage S100A9\u2013TLR4 signalling. Schematic summary; arrows denote proposed "
"relationships, and functional blockade of Zn2+ flux remains to be tested.")

ZH_CAP = ("图文摘要。（1）滑膜炎症开关：慢性炎症使低炎症型 KOA 转变为类 RA 的高炎症滑膜状态；正向孟德尔随机化未检出 RA 遗传易感性对原发性 KOA 的效应（OR = 1.007，P = 0.50），提示驱动因素位于滑膜至软骨的局部环路。（2）软骨细胞中 IL-1\u03b2 "
"下游的两条平行效应臂：保护性转录因子 NFIC 缺失伴随 SOX9/TCF7L1 软骨生成程序的崩塌，而 SLC39A8（ZIP8）上调升高细胞内 "
"Zn2+，驱动 MMP3、MMP13 与 ADAMTS5 并抑制 COL2A1 与 ACAN，两条效应臂共同导致软骨细胞外基质降解。（3）双靶点门控占据："
"SLC39A8 内在无序的 224\u2013296 门控区是可成药位点；三个模拟候选物中仅 Tasquinimod 持续占据门控且距孔道最近"
"（≥2 个经典孔道接触的帧比例为 38%/16%），Meloxicam 结合但不保留孔道接触，Deferasirox 结合能最有利却距孔道最远。"
"Tasquinimod 还可阻断巨噬细胞 S100A9\u2013TLR4 信号。本图为示意图，箭头表示所提出的关系，Zn2+ 通量的功能性阻断尚待实验验证。")

def add_ga(src, dst, img, head, cap, ea):
    d = Document(src)
    abstract = d.paragraphs[1]
    h = abstract.insert_paragraph_before()
    r = h.add_run(head); r.bold = True; r.font.size = Pt(13); r.font.name = "Calibri"
    if ea: r._element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:eastAsia"), ea)
    pf = h.paragraph_format; pf.space_before = Pt(14); pf.space_after = Pt(4)
    p = abstract.insert_paragraph_before()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(6); p.paragraph_format.space_after = Pt(6)
    p.add_run().add_picture(img, width=Cm(15.5))
    c = abstract.insert_paragraph_before()
    c.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    c.paragraph_format.space_before = Pt(0); c.paragraph_format.space_after = Pt(10)
    c.paragraph_format.line_spacing = 1.15
    rc = c.add_run(cap); rc.font.size = Pt(9.5); rc.font.name = "Calibri"
    if ea: rc._element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:eastAsia"), ea)
    # side-neutral wording for the disordered gate (no membrane-face claim)
    fixes = [("entrance to the vestibule", "mouth of the vestibule"),
             ("that the entrance is governed", "that the mouth of the vestibule is governed"),
             ("\u524d\u5ead\u5165\u53e3", "\u524d\u5ead\u53e3\u90e8"),
             ("\u901a\u9053\u5165\u53e3\u53d7", "\u524d\u5ead\u53e3\u90e8\u53d7")]
    for p in d.paragraphs:
        for run_ in p.runs:
            for old, new in fixes:
                if old in run_.text:
                    run_.text = run_.text.replace(old, new)
    d.save(dst)
    # verify
    v = Document(dst)
    print(dst, "paras", len(v.paragraphs), "shapes", len(v.inline_shapes),
          "img size cm", round(v.inline_shapes[0].width.cm,2), round(v.inline_shapes[0].height.cm,2))
    for i in range(0,5):
        print("  [",i,"]", v.paragraphs[i].text[:80])
    print("  abstract page_break_before:", v.paragraphs[4].paragraph_format.page_break_before)

img = "submission_JTM/graphical_abstract.png"
for dst in ["manuscript_polished_EN_v11.docx", "submission_JTM/01_Manuscript_EN_JTM.docx"]:
    add_ga("manuscript_polished_EN_v10.docx", dst, img, "Graphical Abstract", EN_CAP, None)
for dst in ["manuscript_polished_ZH_v9.docx", "submission_JTM/01b_Manuscript_ZH.docx"]:
    add_ga("manuscript_polished_ZH_v8.docx", dst, img, "图文摘要", ZH_CAP, "Microsoft YaHei")
