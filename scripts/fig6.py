
import os, sys, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import matplotlib.image as mpimg

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(ROOT, "manuscript_figures")
ART = os.path.join(ROOT, "figures", "_artifact_mirror")
TIF = os.path.join(ROOT, "submission_package", "02_Figures")

import nature_style as ns
MM = ns.MM
W = 180 * MM
ns.apply_style()
C = ns.C


def ax_at(fig, x, y, w, h):
    return fig.add_axes([x, y, w, h])


def make_figure6():
    vina = pd.read_csv(os.path.join(RES, "docking/slc39a8_vina_screening_results.csv"))
    dist = pd.read_csv(os.path.join(RES, "docking/slc39a8_pore_residue_distances.csv"))
    occ = pd.read_csv(os.path.join(RES, "md/analysis/contact_occupancy_statistics.csv"))
    dyn = pd.read_csv(os.path.join(RES, "md/analysis/md_dynamics_statistics.csv"))

    fig = plt.figure(figsize=(W, 134 * MM))
    axA = ax_at(fig, 0.075, 0.600, 0.360, 0.330)
    axB = ax_at(fig, 0.545, 0.600, 0.380, 0.330)
    caxB = ax_at(fig, 0.945, 0.640, 0.007, 0.230)
    axC = ax_at(fig, 0.020, 0.030, 0.440, 0.470)
    axD = ax_at(fig, 0.585, 0.095, 0.360, 0.330)

    # --- A pareto ---------------------------------------------------------
    ax = axA
    x = -vina["Vina_Affinity_kcal"].values
    y = vina["QED"].values
    qcol = [ns.cat_color(c) for c in vina["Category"]]
    ax.axvspan(7.2, x.max() + 0.1, color="#F1F4EE", lw=0, zorder=0)
    ax.axhline(0.70, ls=(0, (2, 2)), color="#9AA2AA", lw=0.5, zorder=1)
    ax.axvline(7.2, ls=(0, (2, 2)), color="#9AA2AA", lw=0.5, zorder=1)
    ax.scatter(x, y, s=18, c=qcol, alpha=0.85, edgecolors="white", lw=0.4, zorder=4)
    label = {"Tasquinimod": (5, 4), "Meloxicam": (-6, 5), "Celecoxib": (5, -5),
             "Sulfasalazine": (5, -4), "Deferasirox": (5, 4), "Upadacitinib": (-6, -5),
             "Paquinimod": (-6, 6), "Methotrexate": (5, -4)}
    for nm, (dx, dy) in label.items():
        row = vina[vina["Name"] == nm]
        if row.empty:
            continue
        px, py = -row.iloc[0]["Vina_Affinity_kcal"], row.iloc[0]["QED"]
        ax.annotate(nm, xy=(px, py), xytext=(dx, dy), textcoords="offset points", fontsize=4.2,
                    ha="left" if dx > 0 else "right", va="bottom" if dy > 0 else "top",
                    color=C["ink"], fontweight="bold" if nm == "Tasquinimod" else "normal", zorder=7)
    ax.set_xlabel("Binding strength |$-\\Delta G$| (kcal/mol)")
    ax.set_ylabel("Drug-likeness (QED)")
    ax.set_xlim(3.2, 9.1)
    ax.set_ylim(0.08, 0.98)
    lg = [mpatches.Patch(facecolor=ns.cat_color(k), label=v) for k, v in [
        ("S100A9", "S100A9 inhibitor"), ("NSAID", "NSAID"), ("DMARD", "DMARD / JAKi"),
        ("Chelator", "Chelator"), ("Natural", "Natural product")]]
    ax.legend(handles=lg, loc="upper left", fontsize=3.8, handlelength=0.7, labelspacing=0.2,
              borderpad=0.2, ncol=1, frameon=True, facecolor="white", framealpha=0.88,
              edgecolor="none")
    ax.text(8.05, 0.955, "drug-like\nwindow", fontsize=3.8, color="#5E6B57", ha="center",
            va="top", linespacing=1.3)
    ns.soft_grid(ax)
    ns.panel(ax, "A", "Affinity vs drug-likeness", dx=-0.205, dy=1.05, tdx=0.075)

    # --- B contact heatmap ------------------------------------------------
    ax = axB
    keep = ["Cys310", "Asp311", "His314", "Asn315", "Glu343", "His347", "Glu348",
            "Asp351", "Asp410", "Glu414"]
    hm = dist.set_index("Name")[keep].copy()
    hm.index = [("EGCG" if n.startswith("Epigallocatechin") else n) for n in hm.index]
    import seaborn as sns
    sns.heatmap(hm, cmap="YlGnBu_r", vmin=2.6, vmax=6.5, annot=True, fmt=".1f",
                annot_kws={"size": 4.2}, linewidths=0.35, linecolor="white", ax=ax,
                cbar=True, cbar_ax=caxB, cbar_kws=dict(ticks=[3, 4, 5, 6]))
    ax.set_xticklabels(keep, rotation=40, ha="right", fontsize=3.9)
    ax.set_yticklabels(hm.index, rotation=0, fontsize=4.0)
    ax.set_xlabel(""); ax.set_ylabel("")
    ax.tick_params(length=0)
    for tick in ax.get_xticklabels():
        if tick.get_text() in ("Asp311", "His314", "His347", "Glu414"):
            tick.set_fontweight("bold")
    caxB.tick_params(labelsize=3.7, length=1.1, width=0.3)
    caxB.set_ylabel("min distance (A)", fontsize=3.9, labelpad=1)
    caxB.yaxis.set_label_position("right")
    caxB.yaxis.tick_right()
    try:
        ax.collections[0].colorbar.outline.set_linewidth(0.3)
    except Exception:
        pass
    ns.panel(ax, "B", "Pore-residue contacts", dx=-0.255, dy=1.05, tdx=0.075)

    # --- C poses ----------------------------------------------------------
    ax = axC
    img = mpimg.imread(os.path.join(RES, "docking/pymol_slc39a8_pore_docking.png"))
    img = img[135:, :, :]
    ax.imshow(img)
    ax.axis("off")
    ax.legend(handles=[Line2D([], [], color="#C0392B", lw=2.2, label="Tasquinimod"),
                       Line2D([], [], color="#7A5EA8", lw=2.2, label="Deferasirox"),
                       Line2D([], [], color="#3E8B68", lw=2.2, label="Meloxicam"),
                       Line2D([], [], color="#B8860B", lw=2.2, label="Sulfasalazine"),
                       Line2D([], [], color="#3BC7C7", lw=2.2, label="ZIP8 pore motif")],
              loc="lower left", bbox_to_anchor=(0.0, -0.005), ncol=3, fontsize=3.8,
              handlelength=1.2, columnspacing=1.0, frameon=False)
    ns.panel(ax, "C", "Gate-occupying poses", dx=-0.015, dy=1.005, tdx=0.028)

    # --- D occupancy ------------------------------------------------------
    ax = axD
    ligs = ["Tasquinimod", "Meloxicam", "Deferasirox"]
    xs = np.arange(len(ligs))
    w = 0.30
    for k, rep in enumerate([1, 2]):
        vals, elo, ehi = [], [], []
        for lg in ligs:
            row = occ[(occ.ligand == lg) & (occ.replica == rep) & (occ.threshold == 2)].iloc[0]
            vals.append(row.fraction)
            elo.append(row.fraction - row.wilson_lo)
            ehi.append(row.wilson_hi - row.fraction)
        cols = [ns.lig_color(l) for l in ligs]
        ax.bar(xs + (k - 0.5) * w, vals, width=w, color=cols, alpha=1.0 if rep == 1 else 0.45,
               edgecolor="white", lw=0.5, yerr=[elo, ehi], capsize=1.6, zorder=3,
               error_kw=dict(lw=0.6, ecolor="#3A3A3A", capthick=0.6))
    ax.set_xticks(xs)
    ax.set_xticklabels(ligs, fontsize=4.3)
    ax.set_ylabel("Frames with $\\geq$2 gate contacts")
    ax.set_ylim(0, 0.52)
    ax.set_xlim(-0.55, 2.55)
    ns.soft_grid(ax, "y")
    for i, lg in enumerate(ligs):
        d1 = dyn[(dyn.ligand == lg) & (dyn.replica == 1)]["dist_mean"].values[0]
        d2 = dyn[(dyn.ligand == lg) & (dyn.replica == 2)]["dist_mean"].values[0]
        ax.text(i, -0.085, "%.2f / %.2f nm" % (d1, d2), ha="center", va="top", fontsize=3.8,
                color=C["mid"], transform=ax.get_xaxis_transform())
    ax.text(0.5, -0.145, "mean ligand-to-pore distance, replica 1 / 2",
            transform=ax.transAxes, ha="center", va="top", fontsize=3.7, color=C["mid"])
    ax.legend(handles=[mpatches.Patch(facecolor="#4A5560", label="Replica 1"),
                       mpatches.Patch(facecolor="#4A5560", alpha=0.45, label="Replica 2")],
              loc="upper right", fontsize=3.9, handlelength=0.8, borderpad=0.2)
    ns.panel(ax, "D", "Membrane gate occupancy", dx=-0.235, dy=1.05, tdx=0.075)

    ns.save(fig, OUT, "Figure6_SLC39A8_Structural_VirtualScreening", art_dir=ART, tif_dir=TIF)


if __name__ == "__main__":
    make_figure6()
