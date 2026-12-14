# -*- coding: utf-8 -*-
"""Extra audit for the cross-sectional / MMP3 fixes."""
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MS = open(os.path.join(ROOT, "Manuscript_OptionA_RA_secondary_KOA_NFIC_SLC39A8.md"), encoding="utf-8").read()
checks = {
    "3.5 cross-sectional qualifier": "cross-sectional ordering of disease stage rather than longitudinal follow-up" in MS,
    "4.2 no 'trajectory tracing'": "full-continuum trajectory tracing" not in MS,
    "4.2 MMP3 explicitly reported": "*r* = +0.322, *P* = 0.0488" in MS,
    "4.2 MMP3 explained via perturbation": "raises `Mmp3` by 5.99 log₂ units while leaving `Nfic` completely unchanged" in MS,
    "4.6 item 6 present": "Cross-sectional design and 'trajectory' language" in MS,
    "no U+FFFD": "\ufffd" not in MS,
}
bad = 0
for k, v in checks.items():
    print(("PASS " if v else "FAIL ") + k)
    bad += 0 if v else 1
print("FAILURES:", bad)

# numeric re-check of the cartilage table claim
import pandas as pd
d = pd.read_csv(os.path.join(ROOT, "results/option_a/option_a_cartilage_ecm_correlations.csv")).rename(columns={"Unnamed: 0": "Gene"}).set_index("Gene")
r = d.loc["MMP3", "NFIC_r"]; p = d.loc["MMP3", "NFIC_P"]
print(f"MMP3 vs NFIC: r={r:.3f} P={p:.4f} -> quoted {r:+.3f}/{p:.4f}")
