
import sys, os
sys.stdout.reconfigure(encoding="utf-8")
import win32com.client as win32
src = os.path.abspath("manuscript_polished_EN_v11.docx")
pdf = os.path.abspath("../_en_v11_p1.pdf")
word = win32.Dispatch("Word.Application")
word.Visible = False
doc = word.Documents.Open(src, ReadOnly=True)
doc.ExportAsFixedFormat(pdf, 17, False, 0, 0, 1, 1)   # pages 1..1
doc.Close(False)
word.Quit()
print("pdf", os.path.getsize(pdf))
try:
    import fitz
    d = fitz.open(pdf)
    pg = d.load_page(0)
    pix = pg.get_pixmap(dpi=120)
    pix.save("../_en_v11_p1.png")
    print("png", pix.width, pix.height)
except Exception as e:
    print("fitz fail", repr(e))
