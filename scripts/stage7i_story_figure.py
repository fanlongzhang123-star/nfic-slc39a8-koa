# -*- coding: utf-8 -*-
"""Compose the intuitive MD story figure (Figure S6) with first run + replica.

Panels: A snapshots (R1), B ligand-pore distance (R1 solid, R2 dashed),
C per-frame contact ribbon (R1), D MM energy (R1 and R2 paired bars).
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.lines import Line2D
import matplotlib.image as mpimg

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(ROOT, "results", "md")
SNAP = os.path.join(ROOT, "figures", "_snapshots")
OUT = os.path.join(ROOT, "figures", "md_story_figure.png")

LIGS = [("TasquinimodFL", "Tasquinimod", "#1F4E9C"),
        ("MeloxicamFL", "Meloxicam", "#B2182B"),
        ("DeferasiroxFL", "Deferasirox", "#1B7A52")]
TAGS = ["t00", "t10", "t20"]
LABELS = ["0 ns", "10 ns", "20 ns"]

dist = pd.read_csv(os.path.join(MD, "analysis", "ligand_pore_distance.csv"))
dist_r2 = pd.read_csv(os.path.join(MD, "analysis", "ligand_pore_distance_replica.csv"))
mm = pd.read_csv(os.path.join(MD, "analysis", "mm_energy_summary.csv")).set_index("ligand")
mm_r2 = pd.read_csv(os.path.join(MD, "analysis", "mm_energy_summary_replica.csv")).set_index("ligand")
ret = pd.read_csv(os.path.join(MD, "analysis", "ligand_retention_summary.csv")).set_index("ligand")
cmp_df = pd.read_csv(os.path.join(MD, "analysis", "replica_comparison.csv"))
pct2_r1 = {r["ligand"]: r["pct_ge2"] for _, r in cmp_df[cmp_df.run == "R1"].iterrows()}
pct2_r2 = {r["ligand"]: r["pct_ge2"] for _, r in cmp_df[cmp_df.run == "R2"].iterrows()}


def load_snaps():
    imgs = {(s, t): mpimg.imread(os.path.join(SNAP, f"{s}_{t}.png")) for s, _, _ in LIGS for t in TAGS}
    xs, ys = [], []
    for arr in imgs.values():
        rgb = arr[..., :3]
        mask = np.any(rgb < 0.985, axis=2)
        yy, xx = np.where(mask)
        xs += [xx.min(), xx.max()]
        ys += [yy.min(), yy.max()]
    pad = 12
    x0, x1 = max(min(xs) - pad, 0), min(max(xs) + pad, arr.shape[1])
    y0, y1 = max(min(ys) - pad, 0), min(max(ys) + pad, arr.shape[0])
    return {k: v[y0:y1, x0:x1] for k, v in imgs.items()}


SNAPS = load_snaps()

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.linewidth": 0.8,
    "axes.edgecolor": "#334155",
    "xtick.color": "#334155",
    "ytick.color": "#334155",
})

fig = plt.figure(figsize=(15.2, 10.4))
outer = fig.add_gridspec(1, 2, width_ratios=[9.2, 5.4], wspace=0.14,
                         left=0.045, right=0.985, top=0.93, bottom=0.06)
left = outer[0].subgridspec(3, 3, hspace=0.06, wspace=0.04)
right = outer[1].subgridspec(3, 1, height_ratios=[1.25, 1.15, 1.0], hspace=0.55)

# ---------------------------------------------------------------- A: snapshots
for r, (sysname, label, col) in enumerate(LIGS):
    for c, tag in enumerate(TAGS):
        ax = fig.add_subplot(left[r, c])
        ax.imshow(SNAPS[(sysname, tag)])
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color("#CBD5E1"); sp.set_linewidth(0.6)
        if r == 0:
            ax.set_title(LABELS[c], fontsize=10, fontweight="bold", pad=4, color="#0F172A")
        if c == 0:
            ax.set_ylabel(label, fontsize=10.5, fontweight="bold", color=col, labelpad=8)

fig.text(0.028, 0.955, "A", fontsize=15, fontweight="bold")
fig.text(0.048, 0.955,
         "Ligand fate in the full-length SLC39A8 vestibule (identical camera; disordered gate in wheat, "
         "seven canonical pore residues in cyan)",
         fontsize=9.5, color="#0F172A", va="center")

# ------------------------------------------------------------ B: pore distance
axB = fig.add_subplot(right[0])
for sysname, label, col in LIGS:
    sub = dist[dist.ligand == label]
    axB.plot(sub.t_ns, sub.d_pore_nm, color=col, lw=1.6, label=label)
    axB.annotate(f"{sub.d_pore_nm.mean():.2f}", xy=(20.4, sub.d_pore_nm.iloc[-1]),
                 fontsize=8.5, color=col, fontweight="bold", va="center")
    sub2 = dist_r2[dist_r2.ligand == label]
    axB.plot(sub2.t_ns, sub2.d_pore_nm, color=col, lw=1.0, ls="--", alpha=0.75)
axB.set_xlim(0, 21.8)
axB.set_xlabel("time (ns)", labelpad=1)
axB.set_ylabel("ligand–pore distance (nm)", labelpad=2)
axB.set_title("B  Distance from the pore centre (solid R1, dashed R2)", loc="left", fontsize=10, fontweight="bold", pad=6)
axB.grid(alpha=0.18, lw=0.6)


# --------------------------------------------------------- C: contact ribbon
axC = fig.add_subplot(right[1])
cmap = ListedColormap(["#F1F5F9", "#BFDBFE", "#60A5FA", "#1D4ED8"])
norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap.N)
mat = []
for sysname, label, col in LIGS:
    d = pd.read_csv(os.path.join(MD, "analysis", sysname, "ligand_retention.csv"))
    mat.append(np.clip(d.n_pore_contacts.values, 0, 3))
mat = np.array(mat)
im = axC.imshow(mat, aspect="auto", cmap=cmap, norm=norm, interpolation="nearest",
                extent=[0, 20, 2.5, -0.5])
axC.set_yticks([0, 1, 2])
axC.set_yticklabels([lbl for _, lbl, _ in LIGS], fontsize=8.5)
for tick, (_, _, col) in zip(axC.get_yticklabels(), LIGS):
    tick.set_color(col); tick.set_fontweight("bold")
axC.set_xlabel("time (ns)", labelpad=1)
axC.set_title("C  Canonical pore contacts per frame (R1)", loc="left", fontsize=10, fontweight="bold", pad=6)
for i, (_, label, col) in enumerate(LIGS):
    axC.text(20.6, i, f"≥2 contacts\nR1 {pct2_r1.get(label, 0):.0f}% · R2 {pct2_r2.get(label, 0):.0f}%",
             fontsize=7.4, color=col, va="center", ha="left", fontweight="bold")
axC.set_xlim(0, 20)
cbar = fig.colorbar(im, ax=axC, orientation="horizontal", pad=0.20, fraction=0.045,
                    aspect=26, ticks=[0, 1, 2, 3])
cbar.ax.set_xticklabels(["0", "1", "2", "≥3"], fontsize=7.5)
cbar.set_label("pore residues within 3.5 Å", fontsize=7.8, labelpad=2)
cbar.outline.set_linewidth(0.5)

# --------------------------------------------------------------- D: MM energy
axD = fig.add_subplot(right[2])
x = np.arange(3)
w = 0.36
v1 = [mm.loc[label, "e_mm_mean_kjmol"] for _, label, _ in LIGS]
e1 = [mm.loc[label, "e_mm_sd_kjmol"] for _, label, _ in LIGS]
v2 = [mm_r2.loc[label, "e_mm_mean_kjmol"] for _, label, _ in LIGS]
e2 = [mm_r2.loc[label, "e_mm_sd_kjmol"] for _, label, _ in LIGS]
cols = [c for _, _, c in LIGS]
b1 = axD.bar(x - w / 2 - 0.01, v1, yerr=e1, capsize=4, width=w, color=cols, alpha=0.95,
             edgecolor="#0F172A", linewidth=0.7)
b2 = axD.bar(x + w / 2 + 0.01, v2, yerr=e2, capsize=4, width=w, color=cols, alpha=0.5,
             edgecolor="#0F172A", linewidth=0.7, hatch="//")
for bars, vals in ((b1, v1), (b2, v2)):
    for b, v in zip(bars, vals):
        axD.annotate(f"{v:+.0f}", (b.get_x() + b.get_width() / 2, v),
                     xytext=(0, 7 if v > 0 else -13), textcoords="offset points",
                     ha="center", fontsize=8.0, fontweight="bold")
axD.axhline(0, color="#0F172A", lw=1.0)
axD.set_xticks(x)
axD.set_xticklabels([lbl for _, lbl, _ in LIGS], fontsize=8.5)
for tick, col in zip(axD.get_xticklabels(), cols):
    tick.set_color(col); tick.set_fontweight("bold")
axD.set_ylabel("MM interaction energy\n(kJ/mol)", labelpad=2)
axD.set_title("D  Ligand–receptor interaction energy (R1 solid, R2 hatched)", loc="left", fontsize=10, fontweight="bold", pad=6)
axD.grid(axis="y", alpha=0.18, lw=0.6)
axD.set_ylim(min(v1 + v2) * 1.85, max(v1 + v2) * 1.32)

axD.text(0.98, 0.03, "Coulomb + Lennard-Jones; not MM/PBSA",
         transform=axD.transAxes, fontsize=7.0, color="#475569", va="bottom", ha="right")

fig.savefig(OUT, dpi=300, facecolor="white", bbox_inches="tight")
print("saved", OUT)
