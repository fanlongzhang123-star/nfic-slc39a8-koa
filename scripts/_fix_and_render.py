
import sys, os
sys.stdout.reconfigure(encoding="utf-8")
import docx
for f in ["manuscript_polished_EN_v11.docx","manuscript_polished_ZH_v9.docx"]:
    d = docx.Document(f)
    d.paragraphs[4].paragraph_format.page_break_before = False
    d.save(f)
    print("saved", f, "paras", len(d.paragraphs), "shapes", len(d.inline_shapes))

import win32com.client as win32
word = win32.Dispatch("Word.Application"); word.Visible = False
for src, pdf, png in [("manuscript_polished_EN_v11.docx","../_en_v11.pdf","../_en_v11_p1.png"),
                      ("manuscript_polished_ZH_v9.docx","../_zh_v9.pdf","../_zh_v9_p1.png")]:
    s = os.path.abspath(src); p = os.path.abspath(pdf)
    doc = word.Documents.Open(s, ReadOnly=True)
    doc.ExportAsFixedFormat(p, 17, False, 0, 0, 1, 1)
    print("pages total", doc.ComputeStatistics(2))
    doc.Close(False)
    import pymupdf
    pg = pymupdf.open(p).load_page(0)
    pix = pg.get_pixmap(dpi=110)
    pix.save(os.path.abspath(png))
    print("png", png, pix.width, pix.height)
word.Quit()
