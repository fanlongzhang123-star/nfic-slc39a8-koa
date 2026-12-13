import os, docx
for p in ["manuscript_polished_EN_v14.docx", "manuscript_polished_ZH_v12.docx"]:
    d = docx.Document(p)
    print(p, "| paras", len(d.paragraphs), "| tables", len(d.tables))
    print("  title:", d.paragraphs[0].text[:110])
    print("  has short title:", any("Short title" in x.text or "短标题" in x.text for x in d.paragraphs))
    for x in d.paragraphs[:8]:
        if "Word count" in x.text or "正文词数" in x.text:
            print("  counts:", x.text)
print()
for root, dirs, files in os.walk("submission_package"):
    for f in sorted(files):
        print(os.path.join(root, f))
print()
d = docx.Document("submission_package/04_Documents/Cover_Letter_JTM.docx")
print("letter title line:", d.paragraphs[7].text[:160])
