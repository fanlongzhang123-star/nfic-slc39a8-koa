# -*- coding: utf-8 -*-
"""Master runner to regenerate ALL upgraded figures and assets into folder A."""
import os
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

STEPS = [
    "render_fig6_pymol.py",
    "make_fig1_fig5.py",
    "make_fig2.py",
    "make_fig3.py",
    "make_fig4.py",
    "make_fig6.py",
    "make_fig7.py",
    "make_supp_s11_s14.py",
    "make_graphical_abstract.py",
]


def main():
    for s in STEPS:
        p = os.path.join(SCRIPT_DIR, s)
        print(f"=== Running {s} ===")
        subprocess.run([sys.executable, p], check=True)
    print("\nAll upgraded figures successfully generated in A/02_Figures and A/preview_png.")


if __name__ == "__main__":
    main()
