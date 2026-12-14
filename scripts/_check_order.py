import docx, sys
from docx.table import Table
from docx.text.paragraph import Paragraph
d = docx.Document(sys.argv[1])
body = d.element.body
out = []
for child in body.iterchildren():
    tag = child.tag.split('}')[-1]
    if tag == 'p':
        t = Paragraph(child, d).text.strip()
        if t.startswith("Table ") or t[:20].startswith("Table"):
            out.append("PARA: " + t[:90])
    elif tag == 'tbl':
        out.append("TABLE rows=%d cols=%d" % (len(Table(child, d).rows), len(Table(child, d).columns)))
for x in out:
    print(x)
