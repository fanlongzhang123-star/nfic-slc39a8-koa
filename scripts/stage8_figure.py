"""Stage 8c — Supplementary Figure S5: full-length SLC39A8 re-docking.

Panels
  A  AlphaFold pLDDT along the 460-aa sequence, with the 224-296 loop shaded
  B  Vina score on the trimmed construct vs the full-length model
  C  Localisation of every re-docked pose relative to the pore box centre and the
     number of canonical pore residues contacted
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(RES, "docking_full")
SUPP = os.path.join(ROOT, "supplementary_materials")

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.titlesize": 11.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
})


def plddt_profile():
    seq, val = [], []
    for line in open(os.path.join(RES, "option_a", "SLC39A8_Q9C0K1_AF.pdb")):
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            seq.append(int(line[22:26]))
            val.append(float(line[60:66]))
    return np.array(seq), np.array(val)


def main():
    scores = pd.read_csv(os.path.join(OUT, "redock_scores.csv"))
    loc = pd.read_csv(os.path.join(OUT, "pose_localisation.csv"))
    # the library keeps names with spaces while pose files use underscores
    for d in (scores, loc):
        d["Key"] = d["Name"].astype(str).str.replace(" ", "_")
    df = scores.merge(loc.drop(columns=["Name"]), on="Key", how="left")

    fig = plt.figure(figsize=(16.5, 11.2))
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.05], hspace=0.34, wspace=0.26)

    # ---------------------------------------------------------------- Panel A
    axA = fig.add_subplot(gs[0, :])
    res, pl = plddt_profile()
    axA.axvspan(224, 296, color="#FDE68A", alpha=0.55, zorder=0,
                label="Deletion in the docking construct (224–296)")
    axA.plot(res, pl, lw=1.1, color="#1D4ED8", label="AlphaFold pLDDT")
    axA.axhline(70, ls="--", lw=1.0, color="#DC2626", label="pLDDT = 70 (confident)")
    axA.axhline(50, ls=":", lw=1.0, color="#7C3AED", label="pLDDT = 50 (low)")
    axA.set_xlim(1, 460)
    axA.set_ylim(0, 100)
    axA.set_xlabel("SLC39A8 residue (Q9C0K1, 460 aa)")
    axA.set_ylabel("pLDDT")
    axA.set_title("A. The Deleted Loop Is an Intrinsically Disordered Region "
                  f"(224–296: mean pLDDT {np.mean([p for r, p in zip(res, pl) if 224 <= r <= 296]):.1f})",
                  loc="left", pad=8)
    axA.legend(loc="lower left", ncol=2, frameon=True)
    axA.grid(alpha=0.18)

    # ---------------------------------------------------------------- Panel B
    axB = fig.add_subplot(gs[1, 0])
    sub = df.dropna(subset=["Vina_trimmed", "Vina_full"])
    sizes = 26 + 12 * sub["n_pore_residue_contacts"].fillna(0)
    sc = axB.scatter(sub["Vina_trimmed"], sub["Vina_full"], s=sizes,
                     c=sub["n_pore_residue_contacts"].fillna(0), cmap="viridis",
                     vmin=0, vmax=5, edgecolor="#0F172A", linewidth=0.5, alpha=0.9)
    lim = [min(sub["Vina_trimmed"].min(), sub["Vina_full"].min()) - 0.4,
           max(sub["Vina_trimmed"].max(), sub["Vina_full"].max()) + 0.4]
    axB.plot(lim, lim, ls="--", lw=1.0, color="#94A3B8", label="identity")
    axB.axhline(lim[0] + 0.02, color="none")
    for nm, dx, dy in [("Tasquinimod", 8, -4), ("Meloxicam", 9, 4),
                       ("Paquinimod", -10, -12), ("Upadacitinib", 8, -10),
                       ("Sulfasalazine", 10, 2), ("Celecoxib", -12, 8),
                       ("Deferasirox", -12, -10), ("Baicalein", 9, -6)]:
        r = sub[sub["Name"].str.replace(" ", "_") == nm]
        if len(r):
            r = r.iloc[0]
            axB.annotate(nm, (r["Vina_trimmed"], r["Vina_full"]), xytext=(dx, dy),
                         textcoords="offset points", fontsize=7.0, color="#0F172A",
                         bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.75))
    axB.set_xlim(lim); axB.set_ylim(lim)
    axB.set_xlabel("Vina ΔG on trimmed construct (kcal/mol)")
    axB.set_ylabel("Vina ΔG on full-length model (kcal/mol)")
    axB.set_title(f"B. Scores Do Not Collapse on the Full-Length Receptor "
                  f"(median Δ = {sub['delta_kcal'].median():+.2f})", loc="left", pad=8)
    cb = fig.colorbar(sc, ax=axB, pad=0.02)
    cb.set_label("canonical pore residues contacted")
    axB.legend(loc="upper left", frameon=True)
    axB.grid(alpha=0.2)

    # ---------------------------------------------------------------- Panel C
    axC = fig.add_subplot(gs[1, 1])
    plot_df = df.sort_values("Vina_full").head(16).iloc[::-1]
    y = np.arange(len(plot_df))
    colors = plt.cm.viridis(np.clip(plot_df["n_pore_residue_contacts"].fillna(0) / 5.0, 0, 1))
    axC.barh(y, -plot_df["Vina_full"], color=colors, edgecolor="#0F172A", linewidth=0.4)
    for i, (_, r) in enumerate(plot_df.iterrows()):
        axC.text(-r["Vina_full"] + 0.06, i,
                 f'{int(r["n_pore_residue_contacts"]) if pd.notna(r["n_pore_residue_contacts"]) else 0}p  '
                 f'{r["min_dist_to_loop_nm"]:.2f}nm',
                 va="center", fontsize=6.9, color="#334155")
    axC.set_yticks(y)
    axC.set_yticklabels(plot_df["Name"], fontsize=7.6)
    for tl in axC.get_yticklabels():
        if tl.get_text() in ("Tasquinimod", "Meloxicam", "Paquinimod",
                             "Upadacitinib", "Sulfasalazine", "Deferasirox"):
            tl.set_fontweight("bold")
            tl.set_color("#B45309")
    axC.set_xlabel("$|-\\Delta G|$ on full-length model (kcal/mol)")
    axC.set_xlim(0, max(-plot_df["Vina_full"].min() + 1.1, 9.6))
    axC.set_title("C. Top Re-Docked Poses Retain the Pore Sub-Site "
                  "(label: pore-residue contacts | distance to loop)", loc="left", pad=8)
    axC.grid(axis="x", alpha=0.2)

    out = os.path.join(SUPP, "FigureS5_FullLength_Redocking.png")
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("saved", out)


if __name__ == "__main__":
    main()
