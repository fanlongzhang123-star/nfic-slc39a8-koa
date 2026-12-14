import docx, re
d = docx.Document("manuscript_polished_EN_v13.docx")
ps = [p.text.strip() for p in d.paragraphs]
start = next(i for i, t in enumerate(ps) if t == "1. Introduction")
end = next(i for i, t in enumerate(ps) if t.startswith("References"))
body = " ".join(ps[start:end])
print("body words (Intro..Data availability):", len(body.split()))
print("paragraphs total:", len(ps), "| tables:", len(d.tables))
abstract = " ".join(ps[ps.index("Abstract"):ps.index("1. Introduction")])
print("abstract+GA words:", len(abstract.split()))
refs = [t for t in ps if re.match(r"^\d+\. ", t)]
print("reference entries:", len(refs))
ges = sorted(set(re.findall(r"GSE\d{4,6}", " ".join(ps))))
print("GEO accessions:", len(ges))
print("cells mentions:", sorted(set(re.findall(r"[\d,]+ (?:single cells|cells)", body)))[:5])
