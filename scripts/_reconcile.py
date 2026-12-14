
# -*- coding: utf-8 -*-
import os, re, shutil
import pandas as pd
from docx import Document
import openpyxl

EN = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v18.docx"
ZH = "ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v16.docx"
A = "ra_koa_study/results/md/analysis/"

def fixdoc(path, pairs):
    d = Document(path); ps = d.paragraphs; n = 0
    for old, new in pairs:
        for i, p in enumerate(ps):
            if old in p.text:
                p.runs[0].text = p.text.replace(old, new)
                for r in p.runs[1:]: r._element.getparent().remove(r._element)
                n += 1
    d.save(path); return n

pairs_en = [
    ("−195.1 ± 17.9", "−195.1 ± 18.0"),
    (" -2.24", " \u22122.24"),
    ("-22% to +38%", "\u221222% to +38%"),
    ("P <= 0.031", "P \u2264 0.031"),
    ("0.976-1.040", "0.976\u20131.040"),
    ("(0.986–1.029)", "(0.986\u20131.029)"),
]
pairs_zh = [
    ("−195.1 ± 17.9", "−195.1 ± 18.0"),
    ("P <= 0.031", "P \u2264 0.031"),
]
print("EN fixed:", fixdoc(EN, pairs_en), "| ZH fixed:", fixdoc(ZH, pairs_zh))

# S25 SD cell
xp = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Tables_S1_to_S25.xlsx"
wb = openpyxl.load_workbook(xp)
ws = wb["Table_S25_Membrane_MD"]
hdr = [c.value for c in ws[1]]
i_sd = hdr.index("MM_energy_sd_kJmol") + 1
for row in ws.iter_rows(min_row=2):
    if row[1].value == "Meloxicam" and row[0].value == "R2":
        row[i_sd - 1].value = 18.0
        print("S25 Meloxicam R2 sd set to 18.0")
wb.save(xp)

# rebuild replica_comparison mm columns
s1 = pd.read_csv(A + "mm_energy_summary.csv")
s2 = pd.read_csv(A + "mm_energy_summary_replica.csv")
rc = pd.read_csv(A + "replica_comparison.csv")
for idx, row in rc.iterrows():
    if row["run"] == "R1":
        src = s1[s1["ligand"] == row["ligand"]].iloc[0]
    else:
        src = s2[s2["ligand"] == row["ligand"]].iloc[0]
    rc.at[idx, "mm_mean_kjmol"] = src["e_mm_mean_kjmol"]
    rc.at[idx, "mm_sd_kjmol"] = src["e_mm_sd_kjmol"]
    rc.at[idx, "lj_mean_kjmol"] = src["e_lj_mean_kjmol"]
    rc.at[idx, "coul_mean_kjmol"] = src["e_coul_mean_kjmol"]
rc.to_csv(A + "replica_comparison.csv", index=False)
print(rc[["ligand", "run", "mm_mean_kjmol", "mm_sd_kjmol"]].to_string(index=False))
dst = "ra_koa_study/repo_public/results_summary/md/replica_comparison.csv"
if os.path.exists(os.path.dirname(dst)):
    shutil.copy2(A + "replica_comparison.csv", dst)
    print("repo copy refreshed")
