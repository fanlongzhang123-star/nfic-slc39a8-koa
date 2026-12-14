
import openpyxl
from docx import Document

SRC = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Tables_S1_to_S25.xlsx"
NEW = "Table_S19_Compartment_Corr"   # 28 chars, Excel limit is 31
wb = openpyxl.load_workbook(SRC)
if "Table_S19_Compartment_Correlation" in wb.sheetnames:
    wb["Table_S19_Compartment_Correlation"].title = NEW
rd = wb["README_Contents"]
for r in range(1, rd.max_row + 1):
    if rd.cell(r, 1).value == "Table_S19_Compartment_Correlation":
        rd.cell(r, 1).value = NEW
wb.save(SRC)
wb.close()

docp = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Information.docx"
doc = Document(docp)
for row in doc.tables[0].rows:
    c = row.cells[0]
    if "Table_S19_Compartment_Correlation" in c.text:
        for para in c.paragraphs:
            for run in para.runs:
                if "Table_S19_Compartment_Correlation" in run.text:
                    run.text = run.text.replace("Table_S19_Compartment_Correlation", NEW)
        if "Table_S19_Compartment_Correlation" in c.text:
            para = c.paragraphs[0]
            para.runs[0].text = c.text.replace("Table_S19_Compartment_Correlation", NEW)
            for rr in para.runs[1:]:
                rr._element.getparent().remove(rr._element)
doc.save(docp)

# ---- verify ----
wb2 = openpyxl.load_workbook(SRC)
names = wb2.sheetnames
print("sheetcount", len(names))
print("maxlen", max(len(n) for n in names), "->", [n for n in names if len(n) > 31])
print("S19 name:", [n for n in names if n.startswith("Table_S19")])
rd2 = wb2["README_Contents"]
for r in range(1, rd2.max_row + 1):
    if str(rd2.cell(r, 1).value).startswith("Table_S19"):
        print("README S19:", rd2.cell(r, 1).value, "|", rd2.cell(r, 5).value)
print("OptionA in sheets:", [n for n in names if "Option" in n])
wb2.close()
doc2 = Document(docp)
print("docx S19 row:", [row.cells[0].text for row in doc2.tables[0].rows if row.cells[0].text.startswith("Table_S19")])
print("docx S18 row:", [row.cells[0].text for row in doc2.tables[0].rows if row.cells[0].text.startswith("Table_S18")])
