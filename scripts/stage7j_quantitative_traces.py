"""Stage 7j — quantitative trajectory traces (Figure S7), first run + independent replica.

Solid = first run (R1); dashed = second replica (R2, distinct initial velocities/seed).
The MM interaction energy lives in Figure S6, so it is not repeated here.
"""
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(ROOT, "results", "md", "analysis")
FIGDIR = os.path.join(ROOT, "figures")
OUT = os.path.join(FIGDIR, "md_ligand_traces.png")

LIGS = [("Tasquinimod", "TasquinimodFL", "#1F4E9C"),
        ("Meloxicam", "MeloxicamFL", "#B2182B"),
        ("Deferasirox", "DeferasiroxFL", "#1B7A52")]

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial"],
    "axes.titlesize": 11.0, "axes.titleweight": "bold",
    "axes.labelsize": 9.5, "xtick.labelsize": 8.2, "ytick.labelsize": 8.2,
    "legend.fontsize": 8.0, "axes.spines.top": False, "axes.spines.right": False,
})


def main():
    fig, ax = plt.subplots(1, 3, figsize=(16.5, 4.4))
    for lig, base, color in LIGS:
        for run, suffix, style in (("R1", "", "-"), ("R2", "_R2", "--")):
            p = os.path.join(MD, base + suffix, "ligand_retention.csv")
            if not os.path.exists(p):
                continue
            d = pd.read_csv(p)
            ax[0].plot(d.time_ns, d.lig_rmsd_A, lw=1.2 if style == "-" else 0.9,
                       ls=style, color=color, alpha=1.0 if style == "-" else 0.75,
                       label=lig if (style == "-") else None)
            ax[1].plot(d.time_ns, d.com_drift_A, lw=1.2 if style == "-" else 0.9,
                       ls=style, color=color, alpha=1.0 if style == "-" else 0.75)
            w = max(1, len(d) // 60)
            ax[2].plot(d.time_ns, d.n_pore_contacts.rolling(w, min_periods=1).mean(),
                       lw=1.6 if style == "-" else 1.0, ls=style, color=color,
                       alpha=1.0 if style == "-" else 0.75)

    ax[0].set_xlabel("time (ns)"); ax[0].set_ylabel("ligand heavy-atom RMSD (Å)")
    ax[0].set_title("A. Ligand RMSD to the equilibrated pose", loc="left")
    ax[0].grid(alpha=0.2)

    ax[1].set_xlabel("time (ns)"); ax[1].set_ylabel("COM drift (Å)")
    ax[1].set_title("B. Centre-of-mass drift (aligned frame)", loc="left")
    ax[1].grid(alpha=0.2)

    ax[2].set_xlabel("time (ns)"); ax[2].set_ylabel("pore contacts (rolling mean)")
    ax[2].set_title("C. Canonical pore residues within 3.5 Å", loc="left")
    ax[2].grid(alpha=0.2)
    ax[2].set_ylim(-0.05, 3.2)

    handles = [Line2D([0], [0], color=c, lw=1.6, label=l) for l, _, c in LIGS]
    handles.append(Line2D([0], [0], color="#475569", lw=1.0, ls="--", label="independent replica (R2)"))
    ax[0].legend(handles=handles, frameon=True, loc="upper left", fontsize=7.4)

    fig.tight_layout()
    fig.savefig(OUT, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("saved", OUT)


if __name__ == "__main__":
    main()
