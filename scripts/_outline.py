import docx, sys, re
p = sys.argv[1] if len(sys.argv)>1 else "manuscript_polished_EN_v11.docx"
d = docx.Document(p)
for i, para in enumerate(d.paragraphs):
    t = para.text.strip()
    if not t:
        continue
    st = para.style.name
    head = bool(re.match(r"^(\d+(\.\d+)*\.?\s|Abstract|Background|Methods|Results|Conclusions?|Discussion|Introduction|References|Figure \d|Table \d|Supplementary)", t))
    if st.startswith("Heading") or head or len(t) < 120:
        print(f"[{i}] <{st[:12]}> {t[:110]}")
