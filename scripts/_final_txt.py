
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document("manuscript_polished_EN_v11.docx")
t93 = d.paragraphs[93].text
k = t93.find("Figure 7")
print("Fig7 in 93:", k>=0, t93[max(0,k-100):k+40] if k>=0 else t93[:200])
t32 = d.paragraphs[32].text
print("\nMethods tail:", t32[-260:])
print("\nFig3 legend C-D:", d.paragraphs[140].text[400:900])
