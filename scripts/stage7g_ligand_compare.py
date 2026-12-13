"""Stage 7g — compare ligand retention across the completed membrane runs.

Reads results/md/analysis/<system>/ligand_retention.csv (written by stage7f) and
plots ligand RMSD, centre-of-mass drift and pore-contact count versus time.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(ROOT, "results", "md", "analysis")
FIGDIR = os.path.join(ROOT, "figures")

SYSTEMS = [("TasquinimodFL", "Tasquinimod", "#1D4ED8"),
           ("MeloxicamFL", "Meloxicam", "#DC2626"),
           ("DeferasiroxFL", "Deferasirox", "#059669")]

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial"],
    "axes.titlesize": 11.0, "axes.titleweight": "bold",
    "axes.labelsize": 9.5, "xtick.labelsize": 8.2, "ytick.labelsize": 8.2,
    "legend.fontsize": 8.0, "axes.spines.top": False, "axes.spines.right": False,
})


def main():
    fig, ax = plt.subplots(2, 2, figsize=(13.5, 9.0))
    ax = ax.ravel()
    summary = []
    for sysname, label, color in SYSTEMS:
        p = os.path.join(MD, sysname, "ligand_retention.csv")
        if not os.path.exists(p):
            continue
        d = pd.read_csv(p)
        ax[0].plot(d.time_ns, d.lig_rmsd_A, lw=1.3, color=color,
                   label=f"{label} (n={d.time_ns.max():.0f} ns)")
        ax[1].plot(d.time_ns, d.com_drift_A, lw=1.3, color=color, label=label)
        # contact count as a rolling mean for legibility
        w = max(1, len(d) // 60)
        ax[2].plot(d.time_ns, d.n_pore_contacts.rolling(w, min_periods=1).mean(),
                   lw=1.6, color=color, label=label)
        summary.append({
            "ligand": label, "ns": round(float(d.time_ns.max()), 1),
            "rmsd_mean_A": round(float(d.lig_rmsd_A.mean()), 2),
            "rmsd_max_A": round(float(d.lig_rmsd_A.max()), 2),
            "com_mean_A": round(float(d.com_drift_A.mean()), 2),
            "contacts_mean": round(float(d.n_pore_contacts.mean()), 2),
            "pct_ge1": round(float((d.n_pore_contacts >= 1).mean()) * 100),
            "pct_ge2": round(float((d.n_pore_contacts >= 2).mean()) * 100),
        })

    ax[0].set_xlabel("time (ns)"); ax[0].set_ylabel("ligand heavy-atom RMSD (Å)")
    ax[0].set_title("A. Ligand RMSD to the equilibrated pose", loc="left")
    ax[0].legend(frameon=True); ax[0].grid(alpha=0.2)

    ax[1].set_xlabel("time (ns)"); ax[1].set_ylabel("COM drift (Å)")
    ax[1].set_title("B. Centre-of-mass drift (aligned frame)", loc="left")
    ax[1].legend(frameon=True); ax[1].grid(alpha=0.2)

    ax[2].set_xlabel("time (ns)"); ax[2].set_ylabel("pore contacts (rolling mean)")
    ax[2].set_title("C. Canonical pore residues within 3.5 Å", loc="left")
    ax[2].legend(frameon=True); ax[2].grid(alpha=0.2)
    ax[2].set_ylim(-0.05, 3.2)

    # Panel D: MM interaction energy (Coulomb + LJ), equilibrated portion
    mm_path = os.path.join(MD, "mm_energy_summary.csv")
    if os.path.exists(mm_path):
        mm = pd.read_csv(mm_path)
        order = [lbl for _, lbl, _ in SYSTEMS if lbl in set(mm.ligand)]
        mm = mm.set_index("ligand").reindex(order).reset_index()
        colors = {lbl: c for _, lbl, c in SYSTEMS}
        bars = ax[3].bar(mm.ligand, mm.e_mm_mean_kjmol,
                         yerr=mm.e_mm_sd_kjmol, capsize=4,
                         color=[colors.get(v, "#64748B") for v in mm.ligand],
                         edgecolor="#0F172A", linewidth=0.6)
        for b, v in zip(bars, mm.e_mm_mean_kjmol):
            ax[3].annotate(f"{v:.0f}", (b.get_x() + b.get_width() / 2, v),
                           xytext=(0, 6 if v >= 0 else -14), textcoords="offset points",
                           ha="center", fontsize=8.5, fontweight="bold")
        ax[3].axhline(0, color="#0F172A", lw=1.0)
        ax[3].set_ylabel("MM interaction energy (kJ/mol)")
        ax[3].set_title("D. Ligand–receptor MM energy (mean ± SD over 0–20 ns)", loc="left")
        ax[3].grid(axis="y", alpha=0.2)
        ax[3].text(0.02, 0.97, "negative = favourable; no implicit-solvent term (not MM/PBSA)",
                   transform=ax[3].transAxes, fontsize=7.2, color="#475569",
                   va="top", ha="left",
                   bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.8))

    fig.tight_layout()
    out = os.path.join(FIGDIR, "md_ligand_retention.png")
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    df = pd.DataFrame(summary)
    df.to_csv(os.path.join(MD, "ligand_retention_summary.csv"), index=False)
    print(df.to_string(index=False))
    print("saved", out)


if __name__ == "__main__":
    main()
