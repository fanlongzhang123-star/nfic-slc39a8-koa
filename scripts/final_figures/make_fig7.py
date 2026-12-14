# -*- coding: utf-8 -*-
"""Upgraded Figure 7: Dissociable two-arm chondrocyte perturbation validation.

Panels:
  A: Catabolic / inflammatory arm (Ad-Zip8 vs IL-1beta paired dumbbell, full positive range)
  B: Homeostatic / anabolic arm (zoomed scale revealing NFIC/SOX9/ACAN dissociation)
  C: Quadrant dissociation scatter (Ad-Zip8 vs IL-1beta log2FC)
  D: Mechanistic dissociation schematic (vector diagram)
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nature_style as ns

MM = ns.MM
W = 180.0 * MM
ns.apply_style()
C = ns.C
P = ns.get_paths()


def _draw_paired_arm(ax, adz, il1, genes, xlim, title, letter, note_zero=False):
    sub_a = adz.loc[genes]
    sub_i = il1.loc[genes]
    # Sort by IL-1beta log2FC for crisp visual flow
    order = sub_i["log2FC"].sort_values(ascending=True).index.tolist()
    y = np.arange(len(order))

    ax.axvline(0, color="#64748B", lw=0.65, ls=(0, (2, 2)), zorder=1)
    for idx, g in enumerate(order):
        ra = sub_a.loc[g]
        ri = sub_i.loc[g]
        va, vi = float(ra["log2FC"]), float(ri["log2FC"])
        pa, pi = float(ra["P_value"]), float(ri["P_value"])
        fa, fi = bool(ra["Significant_FDR_0.05"]), bool(ri["Significant_FDR_0.05"])

        # Connecting bridge bar
        ax.plot([va, vi], [idx, idx], color="#CBD5E1", lw=1.8, zorder=2, solid_capstyle="round")

        # Ad-Zip8 marker (circle, royal blue if significant, hollow if not)
        ax.scatter([va], [idx + 0.10], s=26,
                   facecolor=C["slc39a8"] if fa else "white",
                   edgecolor=C["slc39a8"], lw=0.95, zorder=4)
        # IL-1beta marker (diamond, crimson if significant, hollow if not)
        ax.scatter([vi], [idx - 0.10], s=24, marker="D",
                   facecolor=C["s100a9"] if fi else "white",
                   edgecolor=C["s100a9"], lw=0.95, zorder=5)

        if note_zero and g == "NFIC":
            ax.annotate("Ad-Zip8: P=0.80 (n.s.)", xy=(va, idx + 0.10),
                        xytext=(0.10, idx + 0.25), fontsize=4.9, fontweight="bold",
                        color=C["nfic"], va="center", ha="left",
                        arrowprops=dict(arrowstyle="-|>", color=C["nfic"], lw=0.7, shrinkB=3))
            ax.text(vi - 0.05, idx - 0.16, "IL-1$\\beta$: P=0.010", fontsize=4.6,
                    color=C["s100a9"], va="top", ha="right")

    ax.set_yticks(y)
    ax.set_yticklabels(order, fontsize=5.6)
    for t in ax.get_yticklabels():
        nm = t.get_text()
        if nm == "NFIC":
            t.set_fontweight("bold")
            t.set_color(C["nfic"])
        elif nm == "SLC39A8":
            t.set_fontweight("bold")
            t.set_color(C["slc39a8"])
        elif nm in ("SOX9", "ACAN", "COL2A1", "TCF7L1", "MMP3", "MMP13", "ADAMTS5"):
            t.set_fontweight("bold")

    ax.set_xlim(*xlim)
    ax.set_ylim(-0.65, len(order) - 0.35)
    ax.set_xlabel("log$_2$ fold change vs control")
    ns.soft_grid(ax, "x")
    ns.panel(ax, letter, title, dx=-0.20, dy=1.045, tdx=0.068)


def _draw_schematic(ax):
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6.2)
    ns.hide_axes(ax)

    def box(x, y, w, h, fc, ec, title, sub="", tcol=None, fs=5.8):
        p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.08,rounding_size=0.18",
                           fc=fc, ec=ec, lw=0.95, zorder=3)
        ax.add_patch(p)
        cy = y + h * (0.62 if sub else 0.50)
        ax.text(x + w / 2, cy, title, ha="center", va="center",
                fontsize=fs, fontweight="bold", color=tcol or C["ink"], zorder=4)
        if sub:
            ax.text(x + w / 2, y + h * 0.28, sub, ha="center", va="center",
                    fontsize=4.7, color=C["mid"], zorder=4)

    def arrow(x1, y1, x2, y2, col="#475569", ls="-", lw=1.25, rad=0.0):
        kw = dict(arrowstyle="-|>,head_length=4.2,head_width=2.6", color=col, lw=lw, ls=ls, zorder=4)
        if rad:
            kw["connectionstyle"] = f"arc3,rad={rad}"
        arr = FancyArrowPatch((x1, y1), (x2, y2), **kw)
        ax.add_patch(arr)

    # Top triggers
    box(0.25, 4.95, 3.85, 0.85, "#EBF2FB", C["slc39a8"], "Forced ZIP8 (Ad-Zip8)",
        "Slc39a8 +4.93 log2FC", tcol=C["slc39a8"])
    box(5.90, 4.95, 3.85, 0.85, "#FDF0EE", C["s100a9"], "Inflammatory Cue (IL-1$\\beta$)",
        "Synovial-to-chondrocyte signal", tcol=C["s100a9"])

    # Middle dual-arm nodes (wider boxes + crisp sizing so text fits cleanly inside borders)
    box(0.10, 2.68, 4.45, 1.12, "#EEF4FC", C["slc39a8"], "Catabolic / Zn$^{2+}$ Arm",
        "MMP3 (+5.99), MMP13 (+4.41), ADAMTS5 ↑", tcol=C["slc39a8"], fs=5.3)
    box(5.45, 2.68, 4.45, 1.12, "#ECF7F5", C["nfic"], "Homeostatic NFIC Arm",
        "NFIC ↓ (-0.45)  →  SOX9, ACAN, COL2A1 ↓", tcol=C["nfic"], fs=5.3)

    # Arrows from Ad-Zip8
    arrow(2.18, 4.92, 2.18, 3.88, col=C["slc39a8"], lw=1.5)
    # Dashed blocked/decoupled arrow from Ad-Zip8 to NFIC arm
    arrow(3.95, 4.92, 6.45, 3.88, col="#94A3B8", ls="--", lw=1.05, rad=0.20)
    ax.text(5.10, 4.42, "×  NFIC unchanged\n(log2FC = -0.02, P = 0.80)",
            ha="center", va="center", fontsize=4.2, fontweight="bold", color=C["nfic"],
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=C["nfic"], lw=0.65), zorder=6)

    # Arrows from IL-1beta to BOTH arms
    arrow(6.45, 4.92, 3.70, 3.88, col=C["s100a9"], lw=1.35, rad=-0.20)
    arrow(7.80, 4.92, 7.80, 3.88, col=C["s100a9"], lw=1.45)

    # Bottom convergent outcome
    box(0.85, 0.55, 8.30, 1.05, "#F8FAFC", "#475569",
        "Convergent Cartilage ECM Breakdown & OA Progression",
        "Dual-arm convergence: catabolic proteolysis + loss of chondrogenic repair",
        tcol=C["ink"], fs=5.6)
    arrow(2.35, 2.66, 3.55, 1.66, col=C["slc39a8"], lw=1.35)
    arrow(7.65, 2.66, 6.45, 1.66, col=C["nfic"], lw=1.35)


def make_figure7():
    s23 = pd.read_csv(os.path.join(P["RES"], "perturbation/Table_S23_core_gene_perturbation.csv"))
    adz = s23[s23["Contrast"].str.startswith("Ad-Zip8")].set_index("Gene")
    il1 = s23[s23["Contrast"].str.startswith("IL-1beta")].set_index("Gene")

    cat_genes = [g for g in ["MMP3", "MMP13", "ADAMTS5", "SLC39A8", "SPP1", "CEBPB", "TLR4", "S100A9"]
                 if g in adz.index and g in il1.index]
    hom_genes = [g for g in ["ACAN", "SOX9", "COL2A1", "TCF7L1", "NFIC", "KLF4", "MTF1"]
                 if g in adz.index and g in il1.index]
    all_genes = cat_genes + hom_genes

    fig = plt.figure(figsize=(W, 128.0 * MM))
    axA = fig.add_axes([0.105, 0.575, 0.370, 0.345])
    axB = fig.add_axes([0.105, 0.085, 0.370, 0.365])
    axC = fig.add_axes([0.585, 0.565, 0.385, 0.355])
    axD = fig.add_axes([0.545, 0.055, 0.435, 0.405])

    _draw_paired_arm(axA, adz, il1, cat_genes, xlim=(-0.6, 8.0),
                     title="Catabolic / inflammatory arm", letter="A")
    # Shared legend in top right of Panel A
    lg = [
        Line2D([], [], ls="", marker="o", ms=4.2, mfc=C["slc39a8"], mec=C["slc39a8"], label="Ad-Zip8 (FDR < 0.05)"),
        Line2D([], [], ls="", marker="o", ms=4.2, mfc="white", mec=C["slc39a8"], label="Ad-Zip8 (n.s.)"),
        Line2D([], [], ls="", marker="D", ms=4.0, mfc=C["s100a9"], mec=C["s100a9"], label="IL-1$\\beta$ (FDR < 0.05)"),
        Line2D([], [], ls="", marker="D", ms=4.0, mfc="white", mec=C["s100a9"], label="IL-1$\\beta$ (n.s.)"),
    ]
    axA.legend(handles=lg, loc="lower right", fontsize=4.8, frameon=True,
               facecolor="white", framealpha=0.92, edgecolor="#E2E8F0", borderpad=0.35)

    _draw_paired_arm(axB, adz, il1, hom_genes, xlim=(-1.48, 0.55),
                     title="Homeostatic / anabolic arm (zoom)", letter="B", note_zero=True)

    # --- Panel C: Quadrant dissociation scatter ---------------------------
    ax = axC
    xv = adz.loc[all_genes, "log2FC"].values
    yv = il1.loc[all_genes, "log2FC"].values
    sig_both = (adz.loc[all_genes, "Significant_FDR_0.05"].values) & (il1.loc[all_genes, "Significant_FDR_0.05"].values)
    sig_il_only = (~adz.loc[all_genes, "Significant_FDR_0.05"].values) & (il1.loc[all_genes, "Significant_FDR_0.05"].values)

    # Soft quadrant shading
    ax.axvspan(0, 6.8, ymin=0.21, ymax=1.0, color="#FEF2F2", alpha=0.55, lw=0, zorder=0)
    ax.axvspan(-1.6, 0.25, ymin=0.0, ymax=0.21, color="#ECFDF5", alpha=0.65, lw=0, zorder=0)
    ax.axhline(0, color="#94A3B8", lw=0.65, zorder=1)
    ax.axvline(0, color="#94A3B8", lw=0.65, zorder=1)
    lim = (-1.55, 6.6)
    ax.plot(lim, lim, ls=(0, (3, 2)), color="#94A3B8", lw=0.75, zorder=1)

    for g, xi, yi, sb, sio in zip(all_genes, xv, yv, sig_both, sig_il_only):
        if g == "NFIC":
            col, mk, sz, z = C["nfic"], "s", 34, 7
        elif g == "SLC39A8":
            col, mk, sz, z = C["slc39a8"], "o", 36, 7
        elif sb:
            col, mk, sz, z = "#6B5B95", "o", 22, 5
        elif sio:
            col, mk, sz, z = C["nfic"], "D", 22, 6
        else:
            col, mk, sz, z = "#CBD5E1", "o", 15, 3
        ax.scatter([xi], [yi], s=sz, marker=mk, c=col, edgecolors="white", lw=0.55, zorder=z)

    off = {
        "MMP3": (-6, 3), "MMP13": (-6, 5), "SLC39A8": (-6, -8), "ADAMTS5": (-6, 5),
        "SPP1": (5, -5), "CEBPB": (5, -5), "ACAN": (-6, -2), "SOX9": (-6, -4),
        "NFIC": (-6, 8), "COL2A1": (6, -5), "TCF7L1": (-6, 3),
    }
    for g, xi, yi in zip(all_genes, xv, yv):
        if g not in off:
            continue
        dx, dy = off[g]
        kw = dict(fontsize=5.0, ha="left" if dx > 0 else "right", va="bottom" if dy > 0 else "top", zorder=8)
        if g == "NFIC":
            kw.update(fontweight="bold", color=C["nfic"])
        elif g == "SLC39A8":
            kw.update(fontweight="bold", color=C["slc39a8"])
        else:
            kw.update(color=C["ink"])
        ax.annotate(g, xy=(xi, yi), xytext=(dx, dy), textcoords="offset points", **kw)

    ax.text(0.45, 0.96, "Shared catabolic\nconcordance", transform=ax.transAxes,
            ha="center", va="top", fontsize=4.9, color=C["s100a9"], fontweight="bold")
    ax.annotate("IL-1$\\beta$-biased NFIC /\nmatrix repression", xy=(-0.4, -0.7),
                xytext=(0.14, 0.42), textcoords="axes fraction",
                ha="center", va="center", fontsize=4.8, color=C["nfic"], fontweight="bold",
                arrowprops=dict(arrowstyle="-|>", color=C["nfic"], lw=0.75, shrinkB=4))
    ax.set_xlim(*lim)
    ax.set_ylim(-1.85, 7.8)
    ax.set_xlabel("Ad-Zip8 vs Ad-null (log$_2$FC)")
    ax.set_ylabel("IL-1$\\beta$ vs untreated (log$_2$FC)")
    ns.soft_grid(ax)
    ns.panel(ax, "C", "Arms are dissociable", dx=-0.20, dy=1.045, tdx=0.068)

    # --- Panel D: Mechanistic dissociation schematic ------------------------
    _draw_schematic(axD)
    ns.panel(axD, "D", "Dissociable two-arm mechanism", dx=-0.06, dy=1.015, tdx=0.060)

    ns.save_main(fig, "Figure7_Perturbation_TwoArms")


if __name__ == "__main__":
    make_figure7()
