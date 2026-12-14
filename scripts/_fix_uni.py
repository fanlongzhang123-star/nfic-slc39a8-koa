
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
FIX = {
    "Figure S6A–B": "Figure 6D and Figure S6A–B",
    "rho = ": "ρ = ",
    "<= ": "≤ ",
    ">= ": "≥ ",
    "(A) across canonical": "(Å) across canonical",
    "3.50 A)": "3.50 Å)",
    "IL-1beta": "IL-1β",
    "His314-His347-Asp351-Asp410-Glu414": "His314–His347–Asp351–Asp410–Glu414",
    "ligand-receptor": "ligand–receptor",
    "-0.17": "−0.17", "-0.15": "−0.15", "-0.04": "−0.04", "-7.20": "−7.20",
}
for f in ["manuscript_polished_EN_v11.docx","submission_JTM/01_Manuscript_EN_JTM.docx"]:
    d = docx.Document(f); n = 0
    for p in d.paragraphs:
        for r in p.runs:
            for a, b in FIX.items():
                if a in r.text:
                    r.text = r.text.replace(a, b); n += 1
    d.save(f); print(f, "replacements", n)
