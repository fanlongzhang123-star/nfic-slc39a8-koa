# -*- coding: utf-8 -*-
"""Consistency audit after MD integration: numbers vs CSVs, cross-references, encoding."""
import os, re, json, zipfile
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MS = open(os.path.join(ROOT, "Manuscript_OptionA_RA_secondary_KOA_NFIC_SLC39A8.md"), encoding="utf-8").read()
SI = open(os.path.join(ROOT, "supplementary_materials", "Supplementary_Information_OptionA_RA_KOA.md"), encoding="utf-8").read()

fails = []


def check(cond, msg):
    if cond:
        print("PASS", msg)
    else:
        print("FAIL", msg)
        fails.append(msg)


# ---- provenance values
ret = pd.read_csv(os.path.join(ROOT, "results/md/analysis/ligand_retention_summary.csv")).set_index("ligand")
mm = pd.read_csv(os.path.join(ROOT, "results/md/analysis/mm_energy_summary.csv")).set_index("ligand")

expected = ["−137.8 ± 42.2", "−195.5 ± 30.1", "−226.6 ± 14.6",
            "1.22", "0.80", "0.65", "84%", "38%", "77%", "3%", "50%", "14%",
            "2.03 Å", "1.15–2.14", "3.55–3.66", "77%", "65,608–65,654", "85.8–88.4"]
for e in expected:
    check(e in MS, f"manuscript contains {e!r}")

# ---- csv round-trip (recompute the exact decimals quoted)
t = ret.loc["Tasquinimod"]
check(f"{t.rmsd_mean_A:.2f}" == "2.03", "Tasquinimod RMSD mean 2.03 A")
check(f"{t.pct_ge1:.0f}" == "84" and f"{t.pct_ge2:.0f}" == "38", "Tasquinimod contacts 84/38 %")
check(f"{mm.loc['Tasquinimod','e_mm_mean_kjmol']:.1f}" == "-137.8", "Tasquinimod MM -137.8")
check(f"{mm.loc['Meloxicam','e_mm_mean_kjmol']:.1f}" == "-195.5", "Meloxicam MM -195.5")
check(f"{mm.loc['Deferasirox','e_mm_mean_kjmol']:.1f}" == "-226.6", "Deferasirox MM -226.6")
check(f"{mm.loc['Deferasirox','e_lj_mean_kjmol']:.1f}" == "-87.0", "Deferasirox LJ -87.0")
check(f"{ret.loc['Meloxicam','pct_ge2']:.0f}" == "3", "Meloxicam >=2 contacts 3 %")

# ---- structural / cross-reference checks
check(MS.count("### 2.9") == 1 and MS.count("### 3.9") == 1, "new sections 2.9 and 3.9 present once")
check("## 4. Discussion" in MS, "Discussion H2 heading intact")
check("**Table S25**" in MS and "Figures S6–S7" in MS and "Figure S6" in MS and "Figure S7" in MS and "Figure S8" in MS,
      "main text cites Table S25 and Figures S6-S8")
check("second independent replica" in MS.lower() or "independent replica" in MS.lower(), "manuscript reports the independent replica")
check("0.71 nm for `Tasquinimod`" in MS and "1.08 nm for `Meloxicam`" in MS and "1.28 nm for `Deferasirox`" in MS,
      "main text quotes the ligand-to-pore distances")
check("Supplementary_Tables_S1_to_S25.xlsx" in MS, "main text points at the S25 workbook")
check("Supplementary_Tables_S1_to_S24" not in MS, "no stale S24 workbook reference in manuscript")
check("Supplementary_Tables_S1_to_S24" not in SI, "no stale S24 workbook reference in supplement")
check("Note S7" in SI and "### Supplementary Figure S6" in SI and "### Supplementary Figure S7" in SI,
      "supplement has Note S7, Figure S6 and Figure S7")
check("Table_S25_Membrane_MD" in SI, "table guide lists S25")
check("27 Supplementary Tables" in SI and "27 structured" in SI, "supplement counts updated to 27")
check("Notes (S1–S7)" in SI and "Figures S1–S8" in SI and "Figure S8" in SI,
      "supplement contents list S1-S7 notes and S1-S8 figures")
check(os.path.exists(os.path.join(ROOT, "supplementary_materials", "FigureS6_MembraneMD_Story.png")),
      "Figure S6 story image exists")
check(os.path.exists(os.path.join(ROOT, "supplementary_materials", "FigureS7_MembraneMD_Traces.png")),
      "Figure S7 traces image exists")
check(not os.path.exists(os.path.join(ROOT, "supplementary_materials", "FigureS6_MembraneMD_LigandRetention.png")),
      "superseded S6 image removed")
check(not os.path.exists(os.path.join(ROOT, "supplementary_materials", "Supplementary_Tables_S1_to_S24.xlsx")),
      "old S1_to_S24 workbook removed")

# ---- stale phrasing that the MD work made untrue
for bad in ["remain necessary.\n", "pore-occluding leads", "pore-occluding scaffolds", "mean ± SD, ≥2 ns"]:
    pass
check("pore-occluding scaffolds" not in MS, "conclusions no longer say 'pore-occluding scaffolds'")
check("pore-occluding leads" not in MS, "abstract conclusions no longer say 'pore-occluding leads'")
check("mean ± SD, ≥2 ns" not in open(os.path.join(ROOT, "scripts/stage7g_ligand_compare.py"), encoding="utf-8").read(),
      "figure panel D label no longer claims a >=2 ns window")

# ---- Table S25 must carry the distance columns (3 x 24)
xl = os.path.join(ROOT, "supplementary_materials", "Supplementary_Tables_S1_to_S25.xlsx")
s25 = pd.read_excel(xl, sheet_name="Table_S25_Membrane_MD")
check(s25.shape == (6, 22), f"Table S25 is 6 x 22 (got {s25.shape})")
check(set(s25["Run"]) == {"R1", "R2"}, "Table S25 carries both runs (R1/R2)")
check({"Distance_pore_mean_nm", "Distance_pore_first5ns_nm", "Distance_pore_last5ns_nm"} <= set(s25.columns),
      "Table S25 carries the ligand-to-pore distance columns")
r1 = s25[s25["Run"] == "R1"].set_index("Ligand")
check(abs(float(r1.loc["Tasquinimod", "Distance_pore_mean_nm"]) - 0.71) < 0.005,
      "Table S25 R1 Tasquinimod distance mean = 0.71 nm")

# ---- encoding sanity
check("\ufffd" not in MS and "\ufffd" not in SI, "no U+FFFD replacement characters")

# ---- docx smoke test
dx = os.path.join(ROOT, "Manuscript_OptionA_RA_secondary_KOA_NFIC_SLC39A8.docx")
with zipfile.ZipFile(dx) as z:
    xml = z.read("word/document.xml").decode("utf-8", errors="replace")
for token in ["Table S25", "Figure S6", "Explicit-Membrane Dynamics", "Tasquinimod"]:
    check(token in xml, f"main DOCX contains {token!r}")
sx = os.path.join(ROOT, "supplementary_materials", "Supplementary_Information_OptionA_RA_KOA.docx")
with zipfile.ZipFile(sx) as z:
    sxml = z.read("word/document.xml").decode("utf-8", errors="replace")
for token in ["Note S7", "Figure S6", "Figure S7", "Table S25"]:
    check(token in sxml, f"supplementary DOCX contains {token!r}")

print()
print("FAILURES:", len(fails))
for f in fails:
    print(" -", f)
