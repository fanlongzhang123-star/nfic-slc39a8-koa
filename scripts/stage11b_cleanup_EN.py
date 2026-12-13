from docx import Document
doc = Document("manuscript_polished_EN_v12.docx")
REPL = [
    ("3.5 Step Inflection, Dual-Compartment Cartilage Coupling, and Leakage-Free External Validation",
     "3.5 Step Inflection, Dual-Compartment Cartilage Coupling, and Composition-Adjusted Robustness"),
    ("under leakage-free validation rules. Several limitations must be explicitly noted:",
     "under leakage-free validation rules. What follows are quantitative boundaries, and each of them also defines an experiment that would test the model."),
    ("IL-1beta", "IL-1β"),
    ("Mean +/- SEM", "Mean ± SEM"),
]
n = 0
for p in doc.paragraphs:
    for old, new in REPL:
        if old in p.text:
            t = p.text.replace(old, new)
            runs = p.runs
            if runs:
                runs[0].text = t
                for r in runs[1:]:
                    r._element.getparent().remove(r._element)
            n += 1
doc.save("manuscript_polished_EN_v12.docx")
print("replacements", n)
