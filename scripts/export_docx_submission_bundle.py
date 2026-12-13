import os
import re
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MAIN_MD = os.path.join(ROOT, "Manuscript_OptionA_RA_secondary_KOA_NFIC_SLC39A8.md")
MAIN_DOCX = os.path.join(ROOT, "Manuscript_OptionA_RA_secondary_KOA_NFIC_SLC39A8.docx")
SUPP_MD = os.path.join(ROOT, "supplementary_materials", "Supplementary_Information_OptionA_RA_KOA.md")
SUPP_DOCX = os.path.join(ROOT, "supplementary_materials", "Supplementary_Information_OptionA_RA_KOA.docx")

# Inline LaTeX -> readable Word plain text
_LATEX_SYMBOLS = {
    r"\geq": "≥", r"\ge": "≥", r"\leq": "≤", r"\le": "≤",
    r"\times": "×", r"\pm": "±", r"\approx": "≈", r"\cdot": "·",
    r"\rho": "ρ", r"\beta": "β", r"\alpha": "α", r"\gamma": "γ",
    r"\Delta": "Δ", r"\angle": "∠", r"\circ": "°", r"\to": "→",
    r"\uparrow": "↑", r"\downarrow": "↓", r"\in": "∈", r"\sim": "~",
}


def latex_to_plain(text):
    """Convert inline $...$ LaTeX fragments into readable unicode/plain text."""
    text = text.replace(r"$\mathrm{Zn}^{2+}$", "Zn2+").replace(r"$\mathrm{Mn}^{2+}$", "Mn2+")
    text = text.replace(r"$\sqrt{\text{Lig\_Mean} \times \text{Rec\_Mean}}$", "sqrt(Lig_Mean × Rec_Mean)")
    text = re.sub(r"\$([^$]+)\$", r"\1", text)  # drop math delimiters
    text = text.replace("^\\circ", "°")
    for k, v in _LATEX_SYMBOLS.items():
        text = text.replace(k, v)
    text = re.sub(r"\\(?:text|mathrm|mathit|textbf)\{([^{}]*)\}", r"\1", text)
    text = re.sub(r"\\tilde\{([^{}]*)\}", r"\1~", text)
    text = re.sub(r"\^\{2\+\}", "2+", text)
    text = re.sub(r"\^\{2-\}", "2−", text)
    text = re.sub(r"_\{([^{}]*)\}", r"_\1", text)
    text = re.sub(r"\^\{([^{}]*)\}", r"^(\1)", text)
    text = text.replace("\\", "")
    return text


def set_cell_shading(cell, fill_hex):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill_hex)
    tcPr.append(shd)


def set_cell_margins(cell, top=60, bottom=60, left=100, right=100):
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = OxmlElement("w:tcMar")
    for m, val in [("top", top), ("bottom", bottom), ("left", left), ("right", right)]:
        node = OxmlElement(f"w:{m}")
        node.set(qn("w:w"), str(val))
        node.set(qn("w:type"), "dxa")
        tcMar.append(node)
    tcPr.append(tcMar)


def add_formatted_runs(p, text, base_size=10.5, base_color=RGBColor(15, 23, 42)):
    """Parse **bold**, *italic*, `code`, and [link](url) inline spans cleanly."""
    # Convert markdown links [text](url) -> text
    text = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", text)
    # Replace inline LaTeX with readable plain text
    text = latex_to_plain(text)
    tokens = re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`)", text)
    for tok in tokens:
        if not tok:
            continue
        if tok.startswith("**") and tok.endswith("**"):
            inner = tok[2:-2].replace("`", "").replace("*", "")
            r = p.add_run(inner)
            r.bold = True
            r.font.name = "Calibri"
            r.font.size = Pt(base_size)
            r.font.color.rgb = base_color
        elif tok.startswith("*") and tok.endswith("*"):
            inner = tok[1:-1].replace("`", "").replace("*", "")
            r = p.add_run(inner)
            r.italic = True
            r.font.name = "Calibri"
            r.font.size = Pt(base_size)
            r.font.color.rgb = base_color
        elif tok.startswith("`") and tok.endswith("`"):
            r = p.add_run(tok[1:-1])
            r.font.name = "Consolas"
            r.font.size = Pt(max(base_size - 0.8, 8.5))
            r.font.color.rgb = RGBColor(30, 58, 138)
        else:
            r = p.add_run(tok)
            r.font.name = "Calibri"
            r.font.size = Pt(base_size)
            r.font.color.rgb = base_color


def md_to_docx(md_path, docx_path):
    base_dir = os.path.dirname(md_path)
    doc = Document()
    for sec in doc.sections:
        sec.top_margin = Inches(0.85)
        sec.bottom_margin = Inches(0.85)
        sec.left_margin = Inches(0.9)
        sec.right_margin = Inches(0.9)

    normal_st = doc.styles["Normal"]
    normal_st.font.name = "Calibri"
    normal_st.font.size = Pt(10.5)

    lines = open(md_path, "r", encoding="utf-8").read().splitlines()
    i = 0
    img_count = 0
    tbl_count = 0
    while i < len(lines):
        line = lines[i].rstrip()
        if not line.strip() or line.strip() == "---":
            i += 1
            continue

        # Image line: ![caption](rel_or_abs_path)
        m_img = re.match(r"^!\[(.*?)\]\((.+?)\)$", line.strip())
        if m_img:
            rel_p = m_img.group(2)
            img_p = rel_p if os.path.isabs(rel_p) else os.path.normpath(os.path.join(base_dir, rel_p))
            if os.path.exists(img_p):
                p_img = doc.add_paragraph()
                p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p_img.paragraph_format.space_before = Pt(8)
                p_img.paragraph_format.space_after = Pt(6)
                p_img.add_run().add_picture(img_p, width=Inches(6.4))
                img_count += 1
            i += 1
            continue

        # Markdown table block
        if line.strip().startswith("|") and i + 1 < len(lines) and re.match(r"^\|[\s:\-\|]+\|$", lines[i + 1].strip()):
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i].strip())
                i += 1
            # Parse header & body rows (skip separator row index 1)
            rows_parsed = []
            for r_idx, tl in enumerate(tbl_lines):
                if r_idx == 1:
                    continue
                cells = [c.strip() for c in tl.strip("|").split("|")]
                rows_parsed.append(cells)
            if rows_parsed:
                tbl = doc.add_table(rows=len(rows_parsed), cols=len(rows_parsed[0]))
                tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
                tbl.style = "Table Grid"
                for r_i, r_cells in enumerate(rows_parsed):
                    for c_i, val in enumerate(r_cells):
                        cell = tbl.cell(r_i, c_i)
                        cell.text = ""
                        p_c = cell.paragraphs[0]
                        p_c.paragraph_format.space_before = Pt(2)
                        p_c.paragraph_format.space_after = Pt(2)
                        set_cell_margins(cell, top=55, bottom=55, left=80, right=80)
                        if r_i == 0:
                            set_cell_shading(cell, "1E3A8A")
                            add_formatted_runs(p_c, f"**{val.replace('**', '')}**", base_size=9.0, base_color=RGBColor(255, 255, 255))
                        else:
                            if r_i % 2 == 0:
                                set_cell_shading(cell, "F8FAFC")
                            add_formatted_runs(p_c, val, base_size=8.8)
                p_sp = doc.add_paragraph()
                p_sp.paragraph_format.space_after = Pt(4)
                tbl_count += 1
            continue

        # Headings
        if line.startswith("# "):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(4)
            p.paragraph_format.space_after = Pt(8)
            r = p.add_run(line[2:].replace("`", ""))
            r.bold = True
            r.font.name = "Calibri"
            r.font.size = Pt(16)
            r.font.color.rgb = RGBColor(15, 23, 42)
        elif line.startswith("## "):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(12)
            p.paragraph_format.space_after = Pt(4)
            r = p.add_run(line[3:].replace("`", ""))
            r.bold = True
            r.font.name = "Calibri"
            r.font.size = Pt(13)
            r.font.color.rgb = RGBColor(30, 58, 138)
        elif line.startswith("### "):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(8)
            p.paragraph_format.space_after = Pt(3)
            r = p.add_run(line[4:].replace("`", ""))
            r.bold = True
            r.font.name = "Calibri"
            r.font.size = Pt(11)
            r.font.color.rgb = RGBColor(15, 118, 110)
        elif re.match(r"^\-\s+", line):
            p = doc.add_paragraph(style="List Bullet")
            p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.line_spacing = 1.15
            add_formatted_runs(p, line[2:])
        elif re.match(r"^\d+\.\s+", line):
            p = doc.add_paragraph(style="List Number")
            p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.line_spacing = 1.15
            add_formatted_runs(p, re.sub(r"^\d+\.\s+", "", line))
        else:
            p = doc.add_paragraph()
            p.paragraph_format.space_after = Pt(5)
            p.paragraph_format.line_spacing = 1.18
            add_formatted_runs(p, line)
        i += 1

    doc.save(docx_path)
    print(f"Exported DOCX: {docx_path} ({os.path.getsize(docx_path):,} bytes | tables={tbl_count} | images={img_count})")



def add_formatted_runs(p, text, base_size=10.5, base_color=RGBColor(15, 23, 42)):
    """Inline spans with nested bold+italic support (fixes stray asterisks)."""
    text = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", text)
    text = latex_to_plain(text)

    def _run(inner, bold=False, italic=False, mono=False):
        r = p.add_run(inner)
        r.bold = bold
        r.italic = italic
        if mono:
            r.font.name = "Consolas"
            r.font.size = Pt(max(base_size - 0.8, 8.5))
            r.font.color.rgb = RGBColor(30, 58, 138)
        else:
            r.font.name = "Calibri"
            r.font.size = Pt(base_size)
            r.font.color.rgb = base_color

    token_re = re.compile(r"(\*\*(?:(?!\*\*).)+?\*\*|`[^`]+`|\*[^*\s][^*]*\*)")
    for tok in token_re.split(text):
        if not tok:
            continue
        if tok.startswith("**") and tok.endswith("**") and len(tok) > 4:
            for part in re.split(r"(\*[^*]+\*)", tok[2:-2]):
                if not part:
                    continue
                if part.startswith("*") and part.endswith("*") and len(part) > 2:
                    _run(part[1:-1].replace("`", ""), bold=True, italic=True)
                else:
                    _run(part.replace("`", ""), bold=True)
        elif tok.startswith("`") and tok.endswith("`") and len(tok) > 2:
            _run(tok[1:-1], mono=True)
        elif tok.startswith("*") and tok.endswith("*") and len(tok) > 2:
            _run(tok[1:-1].replace("`", ""), italic=True)
        else:
            _run(tok)


if __name__ == "__main__":
    md_to_docx(MAIN_MD, MAIN_DOCX)
    md_to_docx(SUPP_MD, SUPP_DOCX)
