# -*- coding: utf-8 -*-
"""Upgraded Figure 6: Structure-based prioritization and membrane MD gate occupancy.

Panels:
  A: Affinity vs QED with Pareto frontier + RDKit 2D chemical structures for top MD ligands
  B: Pore-residue contact dot-matrix grouped by canonical ZIP8 structural motifs
  C: PyMOL 3D vestibule close-up (Tasquinimod vs Deferasirox) + 20-ns membrane MD snapshots
  D: Synchronized 20-ns MD composite (distance traces + per-frame contact barcode + >=2 contact occupancy)
"""
import os
import sys
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.image as mpimg
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, BoundaryNorm, Normalize
from matplotlib.lines import Line2D
from rdkit import Chem
from rdkit.Chem import Draw

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nature_style as ns

MM = ns.MM
W = 180.0 * MM
ns.apply_style()
C = ns.C
P = ns.get_paths()


def _rdkit_mol_img(smiles, w=520, h=300):
    mol = Chem.MolFromSmiles(smiles)
    Chem.rdDepictor.Compute2DCoords(mol)
    drawer = Draw.MolDraw2DCairo(w, h)
    opts = drawer.drawOptions()
    opts.clearBackground = False
    opts.bondLineWidth = 2.6
    opts.minFontSize = 18
    opts.padding = 0.06
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    png_bytes = drawer.GetDrawingText()
    import io
    return mpimg.imread(io.BytesIO(png_bytes), format="png")


def make_figure6():
    vina = pd.read_csv(os.path.join(P["RES"], "docking/slc39a8_vina_screening_results.csv"))
    lib = pd.read_csv(os.path.join(P["RES"], "docking/ligand_library.csv")).set_index("Name")
    dist = pd.read_csv(os.path.join(P["RES"], "docking/slc39a8_pore_residue_distances.csv"))
    occ = pd.read_csv(os.path.join(P["RES"], "md/analysis/contact_occupancy_statistics.csv"))
    dyn = pd.read_csv(os.path.join(P["RES"], "md/analysis/md_dynamics_statistics.csv"))
    tr1 = pd.read_csv(os.path.join(P["RES"], "md/analysis/ligand_pore_distance.csv"))
    tr2 = pd.read_csv(os.path.join(P["RES"], "md/analysis/ligand_pore_distance_replica.csv"))

    fig = plt.figure(figsize=(W, 158.0 * MM))

    # Row 1: Panel A scatter + 2D structures | Panel B contact dot-heatmap
    axA = fig.add_axes([0.072, 0.575, 0.278, 0.355])
    axA_chem = fig.add_axes([0.360, 0.575, 0.132, 0.355])
    axB_top = fig.add_axes([0.600, 0.916, 0.330, 0.014])
    axB = fig.add_axes([0.600, 0.575, 0.330, 0.335])
    caxB = fig.add_axes([0.942, 0.625, 0.008, 0.230])

    # Row 2: Panel C (3D docked + 2 MD snapshots) | Panel D (3-tier MD composite)
    axC = fig.add_axes([0.025, 0.055, 0.320, 0.415])
    axC_md1 = fig.add_axes([0.352, 0.337, 0.145, 0.126])
    axC_md2 = fig.add_axes([0.352, 0.196, 0.145, 0.126])
    axC_md3 = fig.add_axes([0.352, 0.055, 0.145, 0.126])

    axD1 = fig.add_axes([0.585, 0.305, 0.370, 0.165])
    axD2 = fig.add_axes([0.585, 0.195, 0.370, 0.070])
    axD3 = fig.add_axes([0.585, 0.055, 0.370, 0.095])

    # ---------------- A: Affinity vs Drug-likeness + Pareto frontier -------
    ax = axA
    x = -vina["Vina_Affinity_kcal"].values
    y = vina["QED"].values
    qcol = [ns.cat_color(c) for c in vina["Category"]]

    ax.axvspan(7.2, 9.15, ymin=(0.70 - 0.08) / (0.98 - 0.08), ymax=1.0,
               color="#EAF4EC", lw=0, zorder=0)
    ax.axhline(0.70, ls=(0, (2, 2)), color="#8896A6", lw=0.55, zorder=1)
    ax.axvline(7.2, ls=(0, (2, 2)), color="#8896A6", lw=0.55, zorder=1)

    # Compute & plot non-dominated Pareto front
    pts = sorted(zip(x, y), key=lambda t: (-t[0], -t[1]))
    pareto = []
    best_y = -1.0
    for px, py in pts:
        if py > best_y:
            pareto.append((px, py))
            best_y = py
    pareto = sorted(pareto)
    if len(pareto) >= 2:
        ax.plot([p[0] for p in pareto], [p[1] for p in pareto],
                color="#475569", lw=0.8, ls=(0, (4, 2)), alpha=0.65, zorder=2, label="Pareto front")

    ax.scatter(x, y, s=16, c=qcol, alpha=0.72, edgecolors="white", lw=0.35, zorder=3)

    # Highlight the 3 MD-evaluated candidates in exact unified colors
    md_marks = [
        ("Tasquinimod", C["tasq"], "*", 78, (4, -18)),
        ("Meloxicam", C["melox"], "D", 28, (-6, -1)),
        ("Deferasirox", C["defer"], "^", 34, (5, -4)),
    ]
    for nm, mcol, mk, msz, (dx, dy) in md_marks:
        row = vina[vina["Name"] == nm].iloc[0]
        px, py = -row["Vina_Affinity_kcal"], row["QED"]
        ax.scatter([px], [py], s=msz, marker=mk, c=mcol, edgecolors="white", lw=0.6, zorder=7)
        ax.annotate(nm, xy=(px, py), xytext=(dx, dy), textcoords="offset points",
                    fontsize=4.9, fontweight="bold", color=mcol,
                    ha="left" if dx > 0 else "right", va="bottom" if dy > 0 else "top", zorder=8)

    for nm, (dx, dy) in [("Celecoxib", (6, 5)), ("Paquinimod", (-38, 10)),
                         ("Upadacitinib", (-30, -12)), ("Sulfasalazine", (5, 3))]:
        row = vina[vina["Name"] == nm].iloc[0]
        px, py = -row["Vina_Affinity_kcal"], row["QED"]
        ax.annotate(nm, xy=(px, py), xytext=(dx, dy), textcoords="offset points",
                    fontsize=4.2, color=C["mid"],
                    ha="left" if dx > 0 else "right", va="bottom" if dy > 0 else "top", zorder=6,
                    bbox=dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.72) if nm == "Upadacitinib" else None)

    ax.text(7.72, 0.965, "Pareto\nwindow", fontsize=4.3, color="#2D6A4F",
            fontweight="bold", ha="center", va="top")
    ax.set_xlabel("Binding strength |$-\\Delta G$| (kcal/mol)")
    ax.set_ylabel("Drug-likeness (QED)")
    ax.set_xlim(3.3, 9.15)
    ax.set_ylim(0.08, 0.98)
    lg = [mpatches.Patch(facecolor=ns.cat_color(k), label=v) for k, v in [
        ("S100A9", "S100A9 inh."), ("NSAID", "NSAID"), ("DMARD", "DMARD / JAKi"),
        ("Chelator", "Chelator"), ("Natural", "Natural")]]
    lg = lg + [
        Line2D([], [], ls="", marker="*", ms=5.0, mfc=C["tasq"], mec="white", label="Tasq (MD)"),
        Line2D([], [], ls="", marker="D", ms=3.2, mfc=C["melox"], mec="white", label="Meloxicam (MD)"),
        Line2D([], [], ls="", marker="^", ms=3.4, mfc=C["defer"], mec="white", label="Deferasirox (MD)"),
    ]
    lg = lg + [Line2D([], [], color="#475569", lw=0.9, ls=(0, (4, 2)), label="Pareto front")]
    ax.legend(handles=lg, loc="upper left", fontsize=4.2, handlelength=0.75, labelspacing=0.22,
              borderpad=0.25, frameon=True, facecolor="white", framealpha=0.9, edgecolor="none")
    ns.soft_grid(ax)
    ns.panel(ax, "A", "Pareto virtual screening (n = 42)", dx=-0.24, dy=1.045, tdx=0.078)

    # ---------------- A_chem: Stacked RDKit 2D structure cards --------------
    ax = axA_chem
    ax.set_xlim(0, 1); ax.set_ylim(0, 3.05)
    ns.hide_axes(ax)
    cards = [
        ("Tasquinimod", C["tasq"], "|$\\Delta$G| 7.66 · QED 0.72", "Highest occupancy (MD)"),
        ("Meloxicam", C["melox"], "|$\\Delta$G| 7.55 · QED 0.86", "Loses pore contact (MD)"),
        ("Deferasirox", C["defer"], "|$\\Delta$G| 7.59 · QED 0.50", "Farthest from pore (MD)"),
    ]
    for idx, (nm, col, stat_txt, fate_txt) in enumerate(cards):
        y0 = 2.04 - idx * 1.02
        card = mpatches.FancyBboxPatch((0.02, y0), 0.96, 0.94,
                                       boxstyle="round,pad=0.01,rounding_size=0.05",
                                       fc="#FAFBFD", ec=col, lw=0.85, zorder=1)
        ax.add_patch(card)
        ax.text(0.50, y0 + 0.87, nm, ha="center", va="top", fontsize=4.8,
                fontweight="bold", color=col, zorder=3)
        img_mol = _rdkit_mol_img(lib.loc[nm, "SMILES"])
        ax.imshow(img_mol, extent=[0.06, 0.94, y0 + 0.24, y0 + 0.78], aspect="auto", zorder=2)
        ax.text(0.50, y0 + 0.17, stat_txt, ha="center", va="center", fontsize=4.2, color=C["ink"], zorder=3)
        ax.text(0.50, y0 + 0.06, fate_txt, ha="center", va="center", fontsize=4.1,
                fontweight="bold", color=col, zorder=3)

    # ---------------- B: Pore-residue contact dot-matrix --------------------
    keep = ["Cys310", "Asp311", "His314", "Asn315", "Asp318", "Glu343", "Glu344", "His347",
            "Glu348", "Asp351", "Asp410", "Glu414"]
    hm = dist.set_index("Name")[keep].copy()
    hm.index = [("EGCG" if n.startswith("Epigallocatechin") else n) for n in hm.index]

    # Motif bar above B
    motifs = [
        (0, 5, "#3B6FB6", "CDALHNFID (310–318)"),
        (5, 10, "#0F766E", "EEFPHELGD (343–351)"),
        (10, 12, "#B8564C", "TM7"),
    ]
    axB_top.set_xlim(-0.5, len(keep) - 0.5)
    axB_top.set_ylim(0, 1)
    ns.hide_axes(axB_top)
    for x0, x1, mcol, mlab in motifs:
        axB_top.add_patch(mpatches.Rectangle((x0 - 0.44, 0.05), (x1 - x0) - 0.12, 0.35,
                                             fc=mcol, ec="none"))
        axB_top.text(0.5 * (x0 + x1 - 1), 0.52, mlab, ha="center", va="bottom",
                     fontsize=4.3, fontweight="bold", color=mcol)

    ax = axB
    cmap_d = LinearSegmentedColormap.from_list("pore_dist", ["#0D3B66", "#2E6F9E", "#7CB3C9", "#DDE6EC"])
    norm_d = Normalize(vmin=2.7, vmax=6.8)
    nrows, ncols = hm.shape
    for r_i, lig_name in enumerate(hm.index):
        for c_i, res_name in enumerate(keep):
            dval = float(hm.iloc[r_i, c_i])
            dclip = np.clip(dval, 2.7, 6.8)
            closeness = (6.8 - dclip) / (6.8 - 2.7)
            sz = 18 + 95 * (closeness ** 1.35)
            col_c = cmap_d(norm_d(dclip))
            y_pos = nrows - 1 - r_i
            ax.scatter([c_i], [y_pos], s=sz, color=col_c, edgecolors="white", lw=0.35, zorder=3)
            if dval <= 3.65:
                ax.text(c_i, y_pos, f"{dval:.1f}", ha="center", va="center",
                        fontsize=4.0, color="white" if dval < 3.45 else C["ink"],
                        fontweight="bold", zorder=4)

    ax.set_xlim(-0.6, ncols - 0.4)
    ax.set_ylim(-0.6, nrows - 0.4)
    ax.set_xticks(range(ncols))
    ax.set_xticklabels(keep, rotation=38, ha="right", fontsize=4.6)
    ax.set_yticks(range(nrows))
    ax.set_yticklabels(list(hm.index)[::-1], fontsize=4.6)
    ax.tick_params(length=0)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for t in ax.get_xticklabels():
        if t.get_text() in ("Cys310", "Asp311", "His314", "Asp410", "Glu414"):
            t.set_fontweight("bold")
    for t in ax.get_yticklabels():
        nm = t.get_text()
        if nm in ("Tasquinimod", "Meloxicam", "Deferasirox"):
            t.set_fontweight("bold")
            t.set_color(ns.lig_color(nm))
    ns.soft_grid(ax, "both", color="#F1F4F8")
    sm = plt.cm.ScalarMappable(norm=norm_d, cmap=cmap_d)
    cb = fig.colorbar(sm, cax=caxB)
    cb.set_label("min distance (Å)", fontsize=4.6, labelpad=1.5)
    cb.ax.tick_params(labelsize=4.2, length=1.2, width=0.35)
    cb.ax.invert_yaxis()
    cb.outline.set_linewidth(0.35)
    ns.panel(ax, "B", "Pore-residue contact matrix (≤ 3.6 Å labelled)", dx=-0.29, dy=1.08, tdx=0.075)

    # ---------------- C: PyMOL 3D Vestibule + 20-ns MD end-states ----------
    ax = axC
    with open(os.path.join(P["OUT_ASSET"], "fig6_3d_coords.json"), "r", encoding="utf-8") as f:
        cmeta = json.load(f)
    img3d = mpimg.imread(os.path.join(P["OUT_ASSET"], "fig6_3d_docked_tasq.png"))
    W3, H3 = cmeta["width"], cmeta["height"]
    ax.imshow(img3d)
    ax.set_xlim(0, W3); ax.set_ylim(H3, 0)
    ax.axis("off")

    pts3d = cmeta["points"]
    lbl_spec = [
        ("Asp351", "Asp351\n(EEFPHELGD)", (800, 145), "center", "#0369A1"),
        ("Asp311", "Asp311\n(CDALHNFID)", (1340, 260), "left", "#0369A1"),
        ("His347", "His347\n(EEFPHELGD)", (220, 420), "right", "#0369A1"),
        ("Glu414", "Glu414\n(TM7 gate)", (200, 930), "right", "#0369A1"),
        ("Asp410", "Asp410\n(TM7 gate)", (520, 1260), "center", "#0369A1"),
        ("His314", "His314\n(CDALHNFID)", (1340, 820), "left", "#0369A1"),
        ("Deferasirox", "Deferasirox\n(outer pocket)", (330, 195), "center", C["defer"]),
        ("Tasquinimod", "Tasquinimod\n(deep pore gate)", (1250, 1230), "center", C["tasq"]),
    ]
    for key, txt, xytext, ha, bcol in lbl_spec:
        if key not in pts3d:
            continue
        xy = pts3d[key]
        is_lig = key in ("Tasquinimod", "Deferasirox")
        ax.annotate(
            txt, xy=xy, xytext=xytext, ha=ha, va="center",
            fontsize=4.3 if not is_lig else 4.6, fontweight="bold",
            color=bcol if is_lig else C["ink"],
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=bcol, lw=0.75, alpha=0.92),
            arrowprops=dict(arrowstyle="-|>", color=bcol, lw=0.85, shrinkA=1, shrinkB=4),
            zorder=8,
        )
    ns.panel(ax, "C", "3D candidate poses & 20-ns dynamics", dx=-0.02, dy=1.035, tdx=0.055)

    # Side 20-ns MD end-states (Tasquinimod vs Deferasirox)
    for sub_ax, img_name, title_txt, sub_txt, col in [
        (axC_md1, "fig6_md_tasq_t20.png", "Tasquinimod (20 ns)", "0.71 nm · highest occupancy", C["tasq"]),
        (axC_md2, "fig6_md_melox_t20.png", "Meloxicam (20 ns)", "1.08 nm · loses pore contact", C["melox"]),
        (axC_md3, "fig6_md_defer_t20.png", "Deferasirox (20 ns)", "1.28 nm · farthest from pore", C["defer"]),
    ]:
        im_md = mpimg.imread(os.path.join(P["OUT_ASSET"], img_name))
        sub_ax.imshow(im_md)
        sub_ax.set_xticks([]); sub_ax.set_yticks([])
        for sp in sub_ax.spines.values():
            sp.set_edgecolor(col)
            sp.set_linewidth(1.0)
        sub_ax.text(0.5, 0.96, title_txt, transform=sub_ax.transAxes, ha="center", va="top",
                    fontsize=4.2, fontweight="bold", color=col,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
        sub_ax.text(0.5, 0.04, sub_txt, transform=sub_ax.transAxes, ha="center", va="bottom",
                    fontsize=3.9, color=C["ink"], fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.85))
    axC_md1.text(0.96, 0.25, "IDR\n224–296", transform=axC_md1.transAxes, ha="right", va="center",
                 fontsize=4.1, color="#926311", fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.78))

    # ---------------- D: Synchronized MD Composite ------------------------
    lig_meta = [
        ("TasquinimodFL", "Tasquinimod", C["tasq"]),
        ("MeloxicamFL", "Meloxicam", C["melox"]),
        ("DeferasiroxFL", "Deferasirox", C["defer"]),
    ]

    # D1: 20 ns distance time traces (R1 solid, R2 dashed)
    ax = axD1
    ax.axhspan(0.45, 0.85, color="#EBF3FA", alpha=0.75, lw=0, zorder=0)
    ax.axhline(0.85, ls=(0, (2, 2)), color="#7B93AC", lw=0.55, zorder=1)
    for sysname, lbl, col in lig_meta:
        s1 = tr1[tr1["ligand"] == lbl]
        s2 = tr2[tr2["ligand"] == lbl]
        ax.plot(s1["t_ns"], s1["d_pore_nm"], color=col, lw=1.15, zorder=4, label=lbl)
        ax.plot(s2["t_ns"], s2["d_pore_nm"], color=col, lw=0.75, ls="--", alpha=0.68, zorder=3)
        mu1 = s1["d_pore_nm"].mean()
        ax.text(20.3, s1["d_pore_nm"].iloc[-1], f"{lbl} {mu1:.2f} nm",
                va="center", ha="left", fontsize=4.2, fontweight="bold", color=col)
    ax.text(0.4, 0.50, "Gate-proximal zone", fontsize=4.2, color=C["tasq"], fontweight="bold")
    ax.set_xlim(0, 26.8)
    ax.set_ylim(0.48, 1.56)
    ax.set_xticks([0, 5, 10, 15, 20])
    ax.set_xticklabels([])
    ax.set_ylabel("Pore dist. (nm)", fontsize=5.6)
    ns.soft_grid(ax)
    lg_r = [Line2D([], [], color="#475569", lw=1.1, label="Replica 1"),
            Line2D([], [], color="#475569", lw=0.8, ls="--", label="Replica 2")]
    ax.legend(handles=lg_r, loc="upper right", fontsize=4.2, ncol=2, frameon=True,
              facecolor="white", framealpha=0.88, edgecolor="none", borderpad=0.15)
    ns.panel(ax, "D", "Membrane MD dynamics & gate occupancy", dx=-0.19, dy=1.12, tdx=0.068)

    # D2: Per-frame canonical pore contact barcode (1000 frames, R1)
    ax = axD2
    cmap_bc = ListedColormap(["#F1F5F9", "#BFD7EE", "#5B92C9", "#1D4E89"])
    norm_bc = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap_bc.N)
    mat_bc = []
    for sysname, lbl, col in lig_meta:
        df_ret = pd.read_csv(os.path.join(P["RES"], "md", "analysis", sysname, "ligand_retention.csv"))
        mat_bc.append(np.clip(df_ret["n_pore_contacts"].values, 0, 3))
    mat_bc = np.array(mat_bc)
    ax.imshow(mat_bc, aspect="auto", cmap=cmap_bc, norm=norm_bc, interpolation="nearest",
              extent=[0, 20, 2.5, -0.5])
    ax.set_xlim(0, 26.8)
    ax.axvline(20.0, color="white", lw=1.5, zorder=5)
    ax.set_yticks([0, 1, 2])
    ax.set_yticklabels(["Tasq", "Melox", "Defer"], fontsize=4.6, fontweight="bold")
    for t, (_, _, col) in zip(ax.get_yticklabels(), lig_meta):
        t.set_color(col)
    ax.set_xticks([0, 5, 10, 15, 20])
    ax.set_xlabel("Simulation time (ns)", fontsize=5.4, labelpad=1.2)
    ax.tick_params(axis="y", length=0)
    # Mini discrete legend swatches for barcode (0, 1, 2, >=3)
    for k_idx, (sw_col, sw_lab) in enumerate(zip(["#F1F5F9", "#BFD7EE", "#5B92C9", "#1D4E89"], ["0", "1", "2", "≥3"])):
        bx = 20.5 + k_idx * 1.45
        ax.add_patch(mpatches.Rectangle((bx, -0.25), 0.9, 0.7, fc=sw_col, ec="#94A3B8", lw=0.35, clip_on=False))
        ax.text(bx + 0.45, 0.85, sw_lab, ha="center", va="top", fontsize=4.1, color=C["mid"])
    ax.text(23.4, 1.85, "contacts / frame", ha="center", va="top", fontsize=4.1, color=C["mid"])
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)

    # D3: Horizontal paired occupancy bars (>=2 gate contacts, Wilson 95% CI)
    ax = axD3
    ligs_o = ["Tasquinimod", "Meloxicam", "Deferasirox"]
    ys = np.arange(len(ligs_o))[::-1]
    h = 0.34
    for k, rep in enumerate([1, 2]):
        vals, elo, ehi = [], [], []
        for lg in ligs_o:
            row = occ[(occ.ligand == lg) & (occ.replica == rep) & (occ.threshold == 2)].iloc[0]
            vals.append(row.fraction * 100.0)
            elo.append((row.fraction - row.wilson_lo) * 100.0)
            ehi.append((row.wilson_hi - row.fraction) * 100.0)
        cols = [ns.lig_color(l) for l in ligs_o]
        y_off = ys + (0.18 if rep == 1 else -0.18)
        ax.barh(y_off, vals, height=h, color=cols, alpha=0.95 if rep == 1 else 0.42,
                edgecolor="white", lw=0.4, xerr=[elo, ehi], capsize=1.4, zorder=3,
                error_kw=dict(lw=0.55, ecolor="#334155", capthick=0.55))
        for yp, v, eh, col in zip(y_off, vals, ehi, cols):
            ax.text(v + eh + 1.0, yp, f"{v:.1f}%" if v < 10 else f"{v:.0f}%",
                    va="center", ha="left", fontsize=4.2,
                    fontweight="bold" if rep == 1 else "normal", color=col)
    ax.set_yticks(ys)
    ax.set_yticklabels(ligs_o, fontsize=4.7, fontweight="bold")
    for t, lg in zip(ax.get_yticklabels(), ligs_o):
        t.set_color(ns.lig_color(lg))
    ax.set_xlim(0, 50)
    ax.set_xlabel("Frames with ≥ 2 canonical pore contacts (%)", fontsize=5.4, labelpad=1.2)
    ns.soft_grid(ax, "x")
    ax.legend(handles=[mpatches.Patch(fc="#475569", label="R1"),
                       mpatches.Patch(fc="#475569", alpha=0.42, label="R2")],
              loc="lower right", fontsize=4.2, ncol=2, handlelength=0.8)

    ns.save_main(fig, "Figure6_SLC39A8_Structural_VirtualScreening")


if __name__ == "__main__":
    make_figure6()
