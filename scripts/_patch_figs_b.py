
import sys
sys.stdout.reconfigure(encoding="utf-8")
P = "scripts/generate_manuscript_figures.py"
text = open(P, encoding="utf-8").read()
orig_len = len(text)

def between(t, a, b, new):
    i = t.index(a); j = t.index(b, i)
    return t[:i] + new + t[j:]

fig6 = r'''def make_figure6():
    print("Building Figure 6...")
    vina = pd.read_csv(os.path.join(RES, "docking/slc39a8_vina_screening_results.csv"))
    dist_mat = pd.read_csv(os.path.join(RES, "docking/slc39a8_pore_residue_distances.csv"))
    occ = pd.read_csv(os.path.join(RES, "md/analysis/contact_occupancy_statistics.csv"))
    dyn = pd.read_csv(os.path.join(RES, "md/analysis/md_dynamics_statistics.csv"))

    fig = plt.figure(figsize=(15.8, 12.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.02], hspace=0.34, wspace=0.30)

    def cat_color(c):
        if "S100A9" in c:
            return "#DC2626"
        if "NSAID" in c:
            return "#EA580C"
        if "DMARD" in c or "JAKi" in c:
            return "#1D4ED8"
        if "Chelator" in c:
            return "#7C3AED"
        return "#059669"

    # Panel A: binding affinity vs QED Pareto frontier
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.axvspan(7.2, 8.85, ymin=(0.70 - 0.08) / (0.96 - 0.08), ymax=1.0, color="#DCFCE7", alpha=0.75,
                label="Optimal Drug-Like Window")
    ax1.axvline(7.2, ls="--", color="#15803D", lw=1.0)
    ax1.axhline(0.70, ls="--", color="#15803D", lw=1.0)
    c_cols = [cat_color(c) for c in vina["Category"]]
    ax1.scatter(-vina["Vina_Affinity_kcal"], vina["QED"], c=c_cols,
                s=vina["Ligand_Efficiency"] * 180 + 25, alpha=0.82, edgecolors="black", lw=0.6)
    q_offsets = {
        "Meloxicam": (5.55, 0.90), "Paquinimod": (5.20, 0.80), "Upadacitinib": (5.10, 0.71),
        "Celecoxib": (7.95, 0.85), "Tasquinimod": (7.95, 0.68), "Sulfasalazine": (7.95, 0.56),
        "Deferasirox": (7.95, 0.45), "Methotrexate": (7.95, 0.25),
        "Doxycycline": (5.05, 0.36), "TPEN": (5.15, 0.24),
    }
    for nm, (tx, ty) in q_offsets.items():
        row = vina[vina["Name"] == nm]
        if not row.empty:
            r0 = row.iloc[0]
            px, py = -r0["Vina_Affinity_kcal"], r0["QED"]
            ax1.annotate(nm, xy=(px, py), xytext=(tx, ty), fontsize=7.6,
                         ha="left" if tx > px else "right", va="center",
                         fontweight="bold" if nm in ("Tasquinimod", "Meloxicam", "Celecoxib", "Sulfasalazine", "Deferasirox") else "normal",
                         bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#CBD5E1", lw=0.6, alpha=0.90),
                         arrowprops=dict(arrowstyle="-", color="#475569", lw=0.75, shrinkB=4))
    ax1.set_xlim(3.3, 9.25)
    ax1.set_ylim(0.08, 0.96)
    ax1.set_xlabel("Binding Strength |$-\\Delta G$| (kcal/mol)")
    ax1.set_ylabel("Quantitative Estimate of Drug-likeness (QED)")
    ax1.set_title("A. Affinity vs Drug-Likeness Pareto Frontier (42 Compounds)", loc="left", pad=8)
    ax1.legend(loc="lower left", frameon=True, fontsize=7.6)
    ax1.grid(alpha=0.2)

    # Panel B: contact-distance heatmap across canonical pore residues
    ax2 = fig.add_subplot(gs[0, 1])
    keep_res = ["Cys310", "Asp311", "His314", "Asn315", "Glu343", "His347", "Glu348", "Asp351", "Asp410", "Glu414"]
    hm_d = dist_mat.set_index("Name")[keep_res].copy()
    hm_d.index = [n.replace("Epigallocatechin gallate", "EGCG") for n in hm_d.index]
    sns.heatmap(hm_d, cmap="YlGnBu_r", vmin=2.6, vmax=6.5, annot=True, fmt=".1f",
                annot_kws={"size": 7.4}, linewidths=0.45, linecolor="white", ax=ax2,
                cbar_kws={"label": r"Min Heavy-Atom Distance ($\mathrm{\AA}$)"})
    ax2.set_title("B. 3D Contact Profiling Across Canonical ZIP8 Pore Residues", loc="left", pad=8)
    ax2.set_xticklabels(ax2.get_xticklabels(), rotation=28, ha="right", fontsize=8.2, fontweight="bold")
    ax2.set_yticklabels(ax2.get_yticklabels(), rotation=0, fontsize=7.8)

    # Panel C: PyMOL pore-occlusion poses
    ax3 = fig.add_subplot(gs[1, 0])
    pymol_img = mpimg.imread(os.path.join(RES, "docking/pymol_slc39a8_pore_docking.png"))
    ax3.imshow(pymol_img)
    ax3.axis("off")
    ax3.set_title("C. 3D Pore-Occlusion Poses in the SLC39A8 Vestibule (PyMOL)", loc="left", pad=8)

    # Panel D: explicit-membrane gate occupancy across two replicas
    ax4 = fig.add_subplot(gs[1, 1])
    ligands = ["Tasquinimod", "Meloxicam", "Deferasirox"]
    disp = {"Tasquinimod": "#1D4ED8", "Meloxicam": "#DC2626", "Deferasirox": "#047857"}
    xpos = np.arange(len(ligands))
    w = 0.36
    for k, rep in enumerate([1, 2]):
        vals, elo, ehi = [], [], []
        for lig in ligands:
            row = occ[(occ.ligand == lig) & (occ.replica == rep) & (occ.threshold == 2)].iloc[0]
            vals.append(row.fraction)
            elo.append(row.fraction - row.wilson_lo)
            ehi.append(row.wilson_hi - row.fraction)
        ax4.bar(xpos + (k - 0.5) * w, vals, width=w, color=[disp[l] for l in ligands],
                alpha=0.95 if rep == 1 else 0.52, hatch=None if rep == 1 else "//",
                edgecolor="white", lw=0.8, yerr=[elo, ehi], capsize=3,
                error_kw=dict(lw=1.0, ecolor="#334155"), label=f"Replica {rep}")
    for j, lig in enumerate(ligands):
        d1 = dyn[(dyn.ligand == lig) & (dyn.replica == 1)]["dist_mean"].values[0]
        d2 = dyn[(dyn.ligand == lig) & (dyn.replica == 2)]["dist_mean"].values[0]
        ax4.text(j, -0.052, f"pore distance {d1:.2f} / {d2:.2f} nm", ha="center", va="top",
                 fontsize=7.4, color="#334155")
        ax4.text(j + 0.5 * w, vals[[l for l in ligands].index(lig)] * 0 + 0.0, "", fontsize=1)
    ax4.set_xticks(xpos)
    ax4.set_xticklabels(ligands, fontsize=9.0, fontweight="bold")
    ax4.tick_params(axis="x", pad=26)
    ax4.set_ylim(0, 0.50)
    ax4.set_ylabel("Fraction of frames with $\\geq$2 canonical pore contacts")
    ax4.set_title("D. Membrane-Dynamics Gate Occupancy (2 x 20 ns)", loc="left", pad=8)
    ax4.legend(loc="upper right", frameon=True, fontsize=7.8)
    ax4.grid(axis="y", alpha=0.2)
    ax4.annotate("only Tasquinimod holds the gate", xy=(0.0, 0.38), xytext=(0.55, 0.44),
                 fontsize=8.0, fontweight="bold", color="#1E3A8A",
                 arrowprops=dict(arrowstyle="->", color="#1D4ED8", lw=1.0))

'''
text = between(text, 'def make_figure6():', '    save_both(fig, "Figure6_SLC39A8_Structural_VirtualScreening.png")', fig6)

fig7 = r'''

# ==============================================================================
# FIGURE 7: Cross-Species Perturbation Validation of the Two Parallel Arms
# ==============================================================================
def make_figure7():
    print("Building Figure 7...")
    s23 = pd.read_csv(os.path.join(RES, "perturbation/Table_S23_core_gene_perturbation.csv"))
    adz = s23[s23["Contrast"].str.startswith("Ad-Zip8")].set_index("Gene")
    il1 = s23[s23["Contrast"].str.startswith("IL-1beta")].set_index("Gene")
    genes = [g for g in ["MMP3", "MMP13", "ADAMTS5", "SLC39A8", "TLR4", "CEBPB", "SPP1",
                         "COL2A1", "ACAN", "SOX9", "TCF7L1", "NFIC", "KLF4", "MTF1", "S100A9"] if g in adz.index]

    fig = plt.figure(figsize=(16.6, 5.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 1.12], wspace=0.62)

    def _bars(ax, df, title, note):
        sub = df.loc[genes].copy().sort_values("log2FC")
        y = np.arange(len(sub))
        cols = ["#DC2626" if v > 0 else "#2563EB" for v in sub["log2FC"]]
        for i, (g, r) in enumerate(sub.iterrows()):
            if not r["Significant_FDR_0.05"]:
                cols[i] = "#94A3B8"
        ax.barh(y, sub["log2FC"], color=cols, alpha=0.9, height=0.68)
        ax.axvline(0, color="black", lw=1.0)
        for i, (g, r) in enumerate(sub.iterrows()):
            st = "***" if r["FDR_BH"] < 0.001 else ("**" if r["FDR_BH"] < 0.01 else ("*" if r["FDR_BH"] < 0.05 else "ns"))
            xoff = 0.12 if r["log2FC"] >= 0 else -0.12
            ax.text(r["log2FC"] + xoff, i, st, va="center", ha="left" if r["log2FC"] >= 0 else "right",
                    fontsize=7.4, color="#334155")
        ax.set_yticks(y)
        ax.set_yticklabels(sub.index, fontsize=8.4, fontweight="bold")
        for lab in ax.get_yticklabels():
            if lab.get_text() == "NFIC":
                lab.set_color("#0F766E")
        ax.set_xlabel("log$_2$ fold change")
        ax.set_title(title, loc="left", pad=8)
        ax.text(0.99, 0.02, note, transform=ax.transAxes, ha="right", va="bottom", fontsize=7.4,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CBD5E1", lw=0.7))
        ax.grid(axis="x", alpha=0.2)

    ax1 = fig.add_subplot(gs[0, 0])
    _bars(ax1, adz, "A. Forced Slc39a8 Overexpression (Ad-Zip8)", "Mmp3 +5.99, Mmp13 +4.41, Adamts5 +1.52\nNfic unchanged (P = 0.796)")
    ax2 = fig.add_subplot(gs[0, 1])
    _bars(ax2, il1, "B. IL-1$\\beta$ Challenge", "Slc39a8 up and Nfic down\nsimultaneous switch")

    ax3 = fig.add_subplot(gs[0, 2])
    shared = [g for g in genes if g in adz.index and g in il1.index]
    xv = adz.loc[shared, "log2FC"].values
    yv = il1.loc[shared, "log2FC"].values
    sig = (adz.loc[shared, "Significant_FDR_0.05"].values) | (il1.loc[shared, "Significant_FDR_0.05"].values)
    ax3.scatter(xv[~sig], yv[~sig], s=42, color="#94A3B8", edgecolors="black", lw=0.6, label="Not significant")
    ax3.scatter(xv[sig], yv[sig], s=52, color="#7C3AED", alpha=0.85, edgecolors="black", lw=0.6, label="FDR < 0.05")
    lim = (-1.6, 6.6)
    ax3.plot(lim, lim, ls=":", color="#64748B", lw=1.0, label="y = x")
    ax3.axhline(0, color="#CBD5E1", lw=0.9)
    ax3.axvline(0, color="#CBD5E1", lw=0.9)
    off = {"NFIC": (10, -14), "SLC39A8": (-8, 12), "MMP3": (-10, 10), "MMP13": (-30, -8),
           "ADAMTS5": (8, 10), "ACAN": (10, -12), "COL2A1": (10, 10)}
    for g, xi, yi in zip(shared, xv, yv):
        dx, dy = off.get(g, (7, 7))
        ax3.annotate(g, xy=(xi, yi), xytext=(dx, dy), textcoords="offset points", fontsize=7.8,
                     fontweight="bold" if g in ("NFIC", "SLC39A8") else "normal",
                     color="#0F766E" if g == "NFIC" else "#0F172A")
    ax3.set_xlim(*lim)
    ax3.set_ylim(*lim)
    ax3.set_xlabel("log$_2$FC (Ad-Zip8 vs Ad-null)")
    ax3.set_ylabel("log$_2$FC (IL-1$\\beta$ vs untreated)")
    ax3.set_title("C. The Two Arms Are Dissociable", loc="left", pad=8)
    ax3.legend(loc="lower right", frameon=True, fontsize=7.4)
    ax3.grid(alpha=0.2)

    save_both(fig, "Figure7_Perturbation_TwoArms.png")


# ==============================================================================
# SUPPLEMENTARY FIGURE S9: AlphaFold2 confidence and Vina ranking (moved from Fig 6)
# ==============================================================================
def make_supp_figure9():
    print("Building Supplementary Figure S9...")
    vina = pd.read_csv(os.path.join(RES, "docking/slc39a8_vina_screening_results.csv"))
    parser = PDBParser(QUIET=True)
    fig = plt.figure(figsize=(15.5, 5.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.0], wspace=0.30)

    ax1 = fig.add_subplot(gs[0, 0])
    s_slc = parser.get_structure("slc", os.path.join(RES, "option_a/SLC39A8_Q9C0K1_AF.pdb"))[0]
    res_slc = [r for r in list(s_slc.get_chains())[0].get_residues() if "CA" in r]
    ax1.plot([r.id[1] for r in res_slc], [r["CA"].get_bfactor() for r in res_slc],
             color="#DC2626", lw=1.7, label="SLC39A8 (ZIP8 TM-core pLDDT=90.4)")
    s_nfic = parser.get_structure("nfic", os.path.join(RES, "option_a/NFIC_P08651_AF.pdb"))[0]
    res_nfic = [r for r in list(s_nfic.get_chains())[0].get_residues() if "CA" in r]
    ax1.plot([r.id[1] for r in res_nfic], [r["CA"].get_bfactor() for r in res_nfic],
             color="#1D4ED8", lw=1.5, alpha=0.85, label="NFIC (MH1=85.6 vs C-term TAD=43.1)")
    ax1.axvspan(224, 296, color="#FEF3C7", alpha=0.55, label="Disordered gate 224-296")
    ax1.axvspan(254, 262, color="#FDE68A", alpha=0.85, label="Lowest-confidence core 254-262")
    ax1.axvspan(310, 414, color="#E0F2FE", alpha=0.55, label="ZIP8 pore vestibule 310-414")
    ax1.axhline(70, ls="--", color="#64748B", lw=1.0)
    ax1.set_xlim(1, 510)
    ax1.set_ylim(20, 102)
    ax1.set_xlabel("Residue Index (aa)")
    ax1.set_ylabel("AlphaFold2 pLDDT Confidence")
    ax1.set_title("A. AlphaFold2 Structural Druggability Profiles", loc="left", pad=8)
    ax1.legend(loc="lower left", frameon=True, fontsize=7.2)
    ax1.grid(alpha=0.2)

    ax2 = fig.add_subplot(gs[0, 1])
    sel_b = pd.concat([vina.head(15), vina[vina["Name"].isin(["Doxycycline", "TPEN", "D-penicillamine"])]]).drop_duplicates("Name")
    sel_b = sel_b.sort_values("Vina_Affinity_kcal", ascending=False).copy()
    sel_b["PlotName"] = sel_b["Name"].replace({"Epigallocatechin gallate": "EGCG"})
    y2 = np.arange(len(sel_b))
    def _cat_color(c):
        if "S100A9" in c:
            return "#DC2626"
        if "NSAID" in c:
            return "#EA580C"
        if "DMARD" in c or "JAKi" in c:
            return "#1D4ED8"
        if "Chelator" in c:
            return "#7C3AED"
        return "#059669"
    bcols = ["#64748B" if n in ("Doxycycline", "TPEN", "D-penicillamine") else _cat_color(c)
             for n, c in zip(sel_b["Name"], sel_b["Category"])]
    ax2.barh(y2, -sel_b["Vina_Affinity_kcal"], color=bcols, alpha=0.88, height=0.68)
    ax2.axvline(6.276, ls="--", color="#475569", lw=1.1, label="TPEN ref. (6.28)")
    for i, (_, r) in enumerate(sel_b.iterrows()):
        ax2.text(-r["Vina_Affinity_kcal"] + 0.08, i, f"{r['Vina_Affinity_kcal']:.2f}", va="center", fontsize=7.2)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(sel_b["PlotName"], fontsize=7.9)
    ax2.set_xlim(0, 11.4)
    ax2.set_xlabel("Docking Score |$-\\Delta G$| (kcal/mol, AutoDock Vina v1.2.5)")
    ax2.set_title("B. Top Pore Candidates vs Reference Controls", loc="left", pad=8)
    leg_b = [mpatches.Patch(color=c, label=l) for c, l in [
        ("#DC2626", "S100A9 Inhib."), ("#EA580C", "NSAID/COX-2"), ("#1D4ED8", "DMARD/JAKi"),
        ("#7C3AED", "Chelator"), ("#059669", "Natural"), ("#64748B", "Control")]]
    ax2.legend(handles=leg_b, loc="lower right", frameon=True, fontsize=6.9)
    ax2.grid(axis="x", alpha=0.2)

    out = os.path.join(ROOT, "supplementary_materials", "FigureS9_AlphaFold_Vina_Ranking.png")
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved 300 DPI figure: {out}")

'''
main_anchor = 'if __name__ == "__main__":'
text = text.replace(main_anchor, fig7 + main_anchor, 1)
text = text.replace(
    "for fn in (make_figure1, make_figure2, make_figure3, make_figure4, make_figure5, make_figure6):",
    "for fn in (make_figure1, make_figure2, make_figure3, make_figure4, make_figure5, make_figure6, make_figure7, make_supp_figure9):",
    1)
open(P, "w", encoding="utf-8").write(text)
print("patched fig6 + fig7 + S9; delta", len(text) - orig_len)
