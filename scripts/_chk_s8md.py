
import sys, re
sys.stdout.reconfigure(encoding="utf-8")
p = "supplementary_materials/Supplementary_Information_OptionA_RA_KOA.md"
txt = open(p, encoding="utf-8").read()
i = txt.find("Figure S8.")
print(txt[i-200:i+1600])
for pat in ["54%", "0.54", "22%", "0.22"]:
    hits = [m.start() for m in re.finditer(pat, txt)]
    print(pat, len(hits))
