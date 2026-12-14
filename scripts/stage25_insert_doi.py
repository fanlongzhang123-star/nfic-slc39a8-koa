
# -*- coding: utf-8 -*-
import os, re, shutil
from docx import Document

ROOT = "ra_koa_study"; PKG = os.path.join(ROOT, "submission_package")
EN = os.path.join(PKG, "01_Manuscript", "Manuscript_EN_JTM_v18.docx")
ZH = os.path.join(PKG, "01_Manuscript", "Manuscript_ZH_v16.docx")
URL = "https://github.com/fanlongzhang123-star/nfic-slc39a8-koa"
DOI = "10.5281/zenodo.25160792"

def patch(path, old, new):
    d = Document(path); n = 0
    for p in d.paragraphs:
        if old in p.text:
            p.runs[0].text = p.text.replace(old, new)
            for r in p.runs[1:]:
                r._element.getparent().remove(r._element)
            n += 1
    d.save(path); return n

n_en = patch(EN, "[GitHub/Zenodo repository URL and DOI to be inserted prior to submission]",
             URL + " and on Zenodo (DOI: " + DOI + ")")
n_zh = patch(ZH, "[投稿前填入 GitHub/Zenodo 仓库链接与 DOI]",
             URL + "，并在 Zenodo 归档（DOI: " + DOI + "）")
print("docx patched:", n_en, n_zh)

# cover letter: no URL promised, leave as is

# repo README citation + badge
rp = os.path.join(ROOT, "repo_public", "README.md")
txt = open(rp, encoding="utf-8").read()
txt = txt.replace("<Zenodo DOI to be inserted>", DOI)
if "zenodo.org/badge" not in txt:
    txt = txt.replace("# NFIC loss and SLC39A8 (ZIP8) activation in inflammation-driven knee osteoarthritis\n",
                      "# NFIC loss and SLC39A8 (ZIP8) activation in inflammation-driven knee osteoarthritis\n\n"
                      "[![DOI](https://zenodo.org/badge/DOI/" + DOI + ".svg)](https://doi.org/" + DOI + ")\n")
open(rp, "w", encoding="utf-8").write(txt)
print("README updated")

# checklist
cp = os.path.join(PKG, "04_Documents", "Submission_Checklist.txt")
c = open(cp, encoding="utf-8").read()
c = c.replace("  [ ] Insert public GitHub/Zenodo URL and DOI in Availability of data and materials (single merged section)",
              "  [x] Repository and DOI inserted: " + URL + " / " + DOI)
open(cp, "w", encoding="utf-8").write(c)
print("checklist updated")

# sync copies
for src, dst in [(EN, os.path.join(ROOT, "manuscript_polished_EN_v18.docx")),
                 (ZH, os.path.join(ROOT, "manuscript_polished_ZH_v16.docx")),
                 (EN, os.path.join(ROOT, "submission_JTM", "01_Manuscript_EN_JTM.docx")),
                 (ZH, os.path.join(ROOT, "submission_JTM", "01b_Manuscript_ZH.docx"))]:
    shutil.copy2(src, dst)
print("copies synced")
