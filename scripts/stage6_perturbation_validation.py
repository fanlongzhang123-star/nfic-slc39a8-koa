"""
Stage 6 — Public perturbation-transcriptome external validation (Enhancement Plan Direction 1).

Datasets
--------
GSE104795  Primary mouse articular chondrocytes, Ad-null (n=4) vs Ad-Zip8 (n=4)
GSE104793  Primary mouse articular chondrocytes, untreated (n=3) vs IL-1beta (n=3)
Platform   Affymetrix Mouse Gene 2.0 ST (GPL16570)

Outputs
-------
results/perturbation/Table_S23_core_gene_perturbation.csv
results/perturbation/Table_S23b_module_gsea_and_cellcycle_sensitivity.csv
supplementary_materials/FigureS4_Perturbation_Validation.png

Design notes
------------
* Probe -> gene symbol via the GPL16570 platform annotation; the probe with the
  highest mean intensity is retained per symbol (identical to probe_gse104795_104793.py).
* Differential expression uses two-sided Student t-tests on log2 values. GSEA is
  ranked on a variance-shrunk moderated t (t_mod) as implemented in
  probe_gse104795_104793.py, so that module-level statistics are directly
  comparable with the archived run. Raw t, t_mod and BH-FDR are all reported.
* Cell-cycle sensitivity analysis: the synovial Candidate_Set_1 module is a
  proliferative-immune composite. Because chondrocytes are post-mitotic, the
  mitotic component can dominate module-level enrichment independently of
  inflammation. Genes annotated to KEGG "Cell cycle" or Reactome "Cell Cycle" /
  "Cell Cycle, Mitotic" are therefore removed and enrichment is recomputed
  (pre-specified sensitivity analysis, not an alternative primary result).
"""

import os
import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

import gseapy as gp

# ----------------------------------------------------------------------------
# Paths (derived from this file so the project is relocatable)
# ----------------------------------------------------------------------------
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
PERT = os.path.join(RES, "perturbation")
REF = os.path.join(ROOT, "data", "references")
SUPP_DIR = os.path.join(ROOT, "supplementary_materials")
os.makedirs(PERT, exist_ok=True)
os.makedirs(SUPP_DIR, exist_ok=True)

DATASETS = [
    {
        "key": "AdZIP8",
        "gse": "GSE104795",
        "label": "Ad-Zip8 vs Ad-null",
        "short": "Ad-Zip8",
        "n_case": 4,
        "n_ctrl": 4,
        "de": "GSE104795_AdZIP8_vs_Ctrl_de.csv",
        "color": "#1D4ED8",
    },
    {
        "key": "IL1b",
        "gse": "GSE104793",
        "label": "IL-1beta vs untreated",
        "short": "IL-1$\\beta$",
        "n_case": 3,
        "n_ctrl": 3,
        "de": "GSE104793_IL1b_vs_Ctrl_de.csv",
        "color": "#DC2626",
    },
]

# 15 focal regulators / matrix effectors requested by the enhancement plan
FOCUS = [
    "SLC39A8", "NFIC", "SOX9", "MMP13", "ADAMTS5",
    "MMP3", "COL2A1", "ACAN", "TCF7L1", "KLF4",
    "MTF1", "S100A9", "TLR4", "CEBPB", "SPP1",
]

# Human-readable role for the table
ROLE = {
    "SLC39A8": "Zn2+/Mn2+ influx channel (focal target)",
    "NFIC": "NFI-family protective transcription factor",
    "SOX9": "Master chondrogenic TF",
    "MMP13": "Collagenase-3, catabolic effector",
    "ADAMTS5": "Aggrecanase-2, catabolic effector",
    "MMP3": "Stromelysin-1, catabolic effector",
    "COL2A1": "Type II collagen, anabolic matrix",
    "ACAN": "Aggrecan, anabolic matrix",
    "TCF7L1": "Wnt repressor, chondro-protective",
    "KLF4": "Repressed master TF (regulon)",
    "MTF1": "Zn2+-responsive metal-regulatory TF",
    "S100A9": "Myeloid alarmin / TLR4 ligand",
    "TLR4": "Innate pattern-recognition receptor",
    "CEBPB": "Repressed master TF (regulon)",
    "SPP1": "Osteopontin, macrophage-associated",
}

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
    "axes.facecolor": "white",
})


# ----------------------------------------------------------------------------
# Gene sets
# ----------------------------------------------------------------------------
def bh_fdr(p):
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    ranked = p[order]
    n = len(p)
    q = ranked * n / (np.arange(n) + 1.0)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out


def load_cell_cycle_genes():
    """KEGG 'Cell cycle' union Reactome 'Cell Cycle' and 'Cell Cycle, Mitotic'."""
    genes = set()
    with open(os.path.join(REF, "KEGG_2021_Human.json"), encoding="utf-8") as f:
        import json
        kegg = json.load(f)
    genes |= {g.upper() for g in kegg.get("Cell cycle", [])}
    with open(os.path.join(REF, "Reactome_2022.json"), encoding="utf-8") as f:
        import json
        rt = json.load(f)
    for term in ("Cell Cycle R-HSA-1640170", "Cell Cycle, Mitotic R-HSA-69278"):
        genes |= {g.upper() for g in rt.get(term, [])}
    return genes


def candidate_sets():
    cand = pd.read_csv(os.path.join(RES, "stage3", "candidate_set_1.csv"), index_col=0)
    up = set(cand[cand["RNA_RA_log2FC"] > 0].index.str.upper())
    dn = set(cand[cand["RNA_RA_log2FC"] < 0].index.str.upper())
    return up, dn, up | dn


def run_prerank(rank_series, gene_sets, label):
    pre = gp.prerank(
        rnk=rank_series,
        gene_sets=gene_sets,
        min_size=5,
        max_size=2000,
        permutation_num=1000,
        seed=42,
        outdir=None,
        verbose=False,
    )
    res = pre.res2d.copy()
    res["Contrast"] = label
    return res


# ----------------------------------------------------------------------------
# Statistical assembly
# ----------------------------------------------------------------------------
def build_tables():
    up, dn, allg = candidate_sets()
    cc = load_cell_cycle_genes()

    core_rows = []
    gsea_rows = []

    for ds in DATASETS:
        de = pd.read_csv(os.path.join(PERT, ds["de"]))
        de = de.drop_duplicates("Gene_Upper").set_index("Gene_Upper")
        de["FDR"] = bh_fdr(de["PValue"].values)

        # ---- core-gene table -------------------------------------------------
        for g in FOCUS:
            if g not in de.index:
                continue
            r = de.loc[g]
            core_rows.append({
                "Contrast": ds["label"],
                "Dataset": ds["gse"],
                "Gene": g,
                "Mouse_Symbol": r["Gene"],
                "Biological_Role": ROLE[g],
                "n_Ctrl": ds["n_ctrl"],
                "n_Case": ds["n_case"],
                "Ctrl_Mean_log2": round(float(r["Ctrl_Mean"]), 4),
                "Case_Mean_log2": round(float(r["Case_Mean"]), 4),
                "log2FC": round(float(r["log2FC"]), 4),
                "t_stat": round(float(r["t_stat"]), 4),
                "t_moderated": round(float(r["t_mod"]), 4),
                "P_value": float(r["PValue"]),
                "FDR_BH": float(r["FDR"]),
                "Significant_FDR_0.05": bool(r["FDR"] < 0.05),
                "Direction": "Up" if r["log2FC"] > 0 else "Down",
            })

        # ---- module GSEA -----------------------------------------------------
        rnk = (de[["t_mod"]]
               .dropna()
               .sort_values("t_mod", ascending=False)["t_mod"])
        rnk.index = rnk.index.str.upper()

        sets_full = {
            "Candidate_Set_1_UP_191": sorted(up & set(rnk.index)),
            "Candidate_Set_1_DOWN_98": sorted(dn & set(rnk.index)),
            "Candidate_Set_1_ALL_289": sorted(allg & set(rnk.index)),
        }
        sets_ccx = {k: sorted(set(v) - cc) for k, v in sets_full.items()}
        n_cc_hit = {k: len(set(v) & cc) for k, v in sets_full.items()}

        res_full = run_prerank(rnk, sets_full, ds["label"])
        res_ccx = run_prerank(rnk, sets_ccx, ds["label"])

        for tag, frame, sets, mode in (
            ("Full module", res_full, sets_full, "All module genes"),
            ("Cell-cycle depleted", res_ccx, sets_ccx, "KEGG/Reactome cell-cycle genes removed"),
        ):
            frame = frame.set_index("Term")
            for term in sets_full:
                if term not in frame.index:
                    continue
                r = frame.loc[term]
                n_set = len(sets[term])
                tag_pct = str(r.get("Tag %", ""))
                n_tag = int(tag_pct.split("/")[0]) if "/" in tag_pct else np.nan
                gsea_rows.append({
                    "Contrast": ds["label"],
                    "Dataset": ds["gse"],
                    "Gene_Set": term,
                    "Analysis": tag,
                    "Gene_Set_Composition": mode,
                    "N_Genes_in_Set": n_set,
                    "N_CellCycle_Removed": n_cc_hit.get(term, 0),
                    "N_Tagged_Hits": n_tag,
                    "ES": round(float(r["ES"]), 4),
                    "NES": round(float(r["NES"]), 4),
                    "NOM_P": round(float(r["NOM p-val"]), 5),
                    "FDR_q": round(float(r["FDR q-val"]), 5),
                    "Direction_Concordant_With_Discovery": bool(
                        (term.endswith("UP_191") and float(r["NES"]) > 0) or
                        (term.endswith("DOWN_98") and float(r["NES"]) < 0) or
                        (term.endswith("ALL_289") and float(r["NES"]) > 0)
                    ),
                })

    core_df = pd.DataFrame(core_rows)
    gsea_df = pd.DataFrame(gsea_rows)
    return core_df, gsea_df, up, dn, cc


# ----------------------------------------------------------------------------
# Figure S4
# ----------------------------------------------------------------------------
def make_fig_s4(core_df, gsea_df, up, dn):
    fig = plt.figure(figsize=(16.5, 11.6))
    outer = GridSpec(2, 2, figure=fig, height_ratios=[1.28, 1.0],
                     hspace=0.34, wspace=0.30)

    # ------------------------------------------------------------------ Panel A
    axA = fig.add_subplot(outer[0, 0])
    genes = [g for g in FOCUS if g in set(core_df["Gene"])]
    y = np.arange(len(genes))[::-1]
    h = 0.38
    for k, ds in enumerate(DATASETS):
        sub = core_df[core_df["Contrast"] == ds["label"]].set_index("Gene").reindex(genes)
        vals = sub["log2FC"].values.astype(float)
        sig = sub["Significant_FDR_0.05"].fillna(False).values.astype(bool)
        off = (k - 0.5) * h
        bars = axA.barh(y + off, vals, height=h, color=ds["color"], alpha=0.90,
                        edgecolor="white", linewidth=0.6, label=ds["short"])
        for yi, v, s, bar in zip(y + off, vals, sig, bars):
            if not np.isfinite(v):
                continue
            axA.annotate(f"{v:+.2f}{'*' if s else ''}",
                         xy=(v, yi), xytext=(4 if v >= 0 else -4, 0),
                         textcoords="offset points", va="center",
                         ha="left" if v >= 0 else "right", fontsize=7.0,
                         fontweight="bold" if s else "normal",
                         color="#0F172A")
    axA.axvline(0, color="#0F172A", lw=1.0)
    axA.set_yticks(y)
    axA.set_yticklabels(genes, fontsize=8.6)
    for tl in axA.get_yticklabels():
        if tl.get_text() in ("NFIC", "SLC39A8"):
            tl.set_fontweight("bold")
            tl.set_color("#B45309")
    axA.set_xlabel("Chondrocyte log$_2$ fold-change (case vs control)")
    axA.set_xlim(-3.4, 9.6)
    axA.set_title("A. Focal Regulators and Matrix Effectors in Two Public Perturbation Models",
                  loc="left", pad=8)
    axA.legend(loc="upper right", frameon=True, fontsize=8.0)
    axA.grid(axis="x", alpha=0.22)
    axA.text(0.012, 0.03, "$\\it{*}$ FDR < 0.05", transform=axA.transAxes,
             ha="left", va="bottom", fontsize=7.6, color="#475569")

    # ------------------------------------------------------------------ Panel B
    subB = outer[0, 1].subgridspec(2, 1, hspace=0.42)
    cc = load_cell_cycle_genes()
    # First pass: build both running-ES profiles so both panels share one y-scale
    es_store = []
    for ds in DATASETS:
        de = pd.read_csv(os.path.join(PERT, ds["de"])).drop_duplicates("Gene_Upper").set_index("Gene_Upper")
        de.index = de.index.str.upper()
        rnk = de["t_mod"].sort_values(ascending=False)
        rnk = rnk[~rnk.index.duplicated()]
        positions = {g: i for i, g in enumerate(rnk.index)}
        N = len(rnk)
        curves = []
        for term, geneset, color in (("UP_191", up, "#B91C1C"), ("DOWN_98", dn, "#1D4ED8")):
            genes = [g for g in geneset if g in positions]
            hitpos = np.array(sorted(positions[g] for g in genes))
            nh = len(hitpos)
            if nh == 0:
                continue
            ind = np.ones(N) * (-1.0 / (N - nh))
            ind[hitpos] = 1.0 / nh
            curves.append((term, np.cumsum(ind), color))
        es_store.append((ds, N, curves))
    ymax = max(np.nanmax(np.abs(c[1])) for _, _, cs in es_store for c in cs) * 1.22

    for k, (ds, N, curves) in enumerate(es_store):
        axB = fig.add_subplot(subB[k])
        for term, es, color in curves:
            gsea_nes = gsea_df[(gsea_df["Contrast"] == ds["label"]) &
                               (gsea_df["Gene_Set"] == f"Candidate_Set_1_{term}") &
                               (gsea_df["Analysis"] == "Full module")]["NES"]
            nes = float(gsea_nes.iloc[0]) if len(gsea_nes) else np.nan
            axB.plot(np.arange(N), es, lw=1.9, color=color,
                     label=f"{term.replace('_', ' ')}  NES = {nes:+.2f}")

        axB.axhline(0, color="#0F172A", lw=0.8, ls="--", alpha=0.6)
        axB.set_xlim(0, N)
        axB.set_ylim(-ymax, ymax)
        axB.set_xlabel(f"Gene rank by moderated $t$ ({N:,} mouse genes)")
        axB.set_ylabel("Running ES")
        axB.set_title(f"B{k + 1}. {ds['short']} — Candidate_Set_1 Module Enrichment",
                      loc="left", pad=6)
        axB.legend(loc="upper left", frameon=True)
        axB.grid(alpha=0.20)

    # ------------------------------------------------------------------ Panel C
    axC = fig.add_subplot(outer[1, 0])
    terms = ["Candidate_Set_1_UP_191", "Candidate_Set_1_DOWN_98", "Candidate_Set_1_ALL_289"]
    term_lbl = ["UP_191", "DOWN_98", "ALL_289"]
    x = np.arange(len(terms))
    w = 0.20
    for k, ds in enumerate(DATASETS):
        for j, analysis in enumerate(["Full module", "Cell-cycle depleted"]):
            sub = gsea_df[(gsea_df["Contrast"] == ds["label"]) &
                          (gsea_df["Analysis"] == analysis)].set_index("Gene_Set")
            vals = [float(sub.loc[t, "NES"]) if t in sub.index else np.nan for t in terms]
            fdr = [float(sub.loc[t, "FDR_q"]) if t in sub.index else np.nan for t in terms]
            off = (k - 0.5) * 2 * w + (j - 0.5) * w * 0.9
            hatch = "" if j == 0 else "//"
            bars = axC.bar(x + off, vals, width=w * 0.9, color=ds["color"],
                           alpha=0.92 if j == 0 else 0.45, hatch=hatch,
                           edgecolor="white", linewidth=0.5,
                           label=f"{ds['short']} — {'full' if j == 0 else 'cell-cycle depleted'}")
            for xi, v, q, b in zip(x + off, vals, fdr, bars):
                if not np.isfinite(v):
                    continue
                axC.annotate(f"{v:+.2f}" + ("*" if np.isfinite(q) and q < 0.05 else ""),
                             xy=(xi, v), xytext=(0, 4 if v >= 0 else -4),
                             textcoords="offset points", ha="center",
                             va="bottom" if v >= 0 else "top", fontsize=6.8)
    axC.axhline(0, color="#0F172A", lw=1.0)
    axC.set_xticks(x)
    axC.set_xticklabels(term_lbl, fontsize=8.4)
    axC.set_ylabel("Normalized Enrichment Score (NES)")
    axC.set_title("C. Cell-Cycle Depletion Sensitivity of Module Enrichment", loc="left", pad=8)
    axC.legend(loc="lower left", frameon=True, fontsize=7.0, ncol=2)
    axC.set_ylim(-2.4, 3.6)
    axC.grid(axis="y", alpha=0.22)

    # ------------------------------------------------------------------ Panel D
    axD = fig.add_subplot(outer[1, 1])
    d0 = pd.read_csv(os.path.join(PERT, DATASETS[0]["de"])).drop_duplicates("Gene_Upper").set_index("Gene_Upper")
    d1 = pd.read_csv(os.path.join(PERT, DATASETS[1]["de"])).drop_duplicates("Gene_Upper").set_index("Gene_Upper")
    common = [g for g in (up | dn) if g in d0.index and g in d1.index]
    xv = d0.loc[common, "log2FC"].values.astype(float)
    yv = d1.loc[common, "log2FC"].values.astype(float)
    ok = np.isfinite(xv) & np.isfinite(yv)
    xv, yv, common_ok = xv[ok], yv[ok], [g for g, o in zip(common, ok) if o]
    r_cc = stats.pearsonr(xv, yv)
    axD.scatter(xv, yv, s=16, color="#64748B", alpha=0.55, edgecolor="none",
                label=f"Candidate_Set_1 orthologs (n = {len(xv)})")
    focus_pts = [(i, g) for i, g in enumerate(common_ok) if g in FOCUS]
    # Hand-tuned label offsets to prevent collision in the crowded origin region
    lbl_off = {
        "SLC39A8": (9, 5),
        "NFIC": (-14, 13),
        "TCF7L1": (12, -13),
        "S100A9": (13, 7),
    }
    for i, g in focus_pts:
        axD.scatter(xv[i], yv[i], s=78, color="#F59E0B", edgecolor="#7C2D12",
                    linewidth=0.9, zorder=5)
        axD.annotate(g, (xv[i], yv[i]), xytext=lbl_off.get(g, (6, 6)),
                     textcoords="offset points", fontsize=7.2, fontweight="bold",
                     color="#7C2D12", zorder=6,
                     bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.72))
    lim = np.nanmax(np.abs(np.concatenate([xv, yv]))) * 1.18
    axD.plot([-lim, lim], [-lim, lim], ls=":", color="#94A3B8", lw=1.0)
    axD.axhline(0, color="#0F172A", lw=0.8, alpha=0.5)
    axD.axvline(0, color="#0F172A", lw=0.8, alpha=0.5)
    axD.set_xlabel("Ad-Zip8 log$_2$FC")
    axD.set_ylabel("IL-1$\\beta$ log$_2$FC")
    axD.set_title(f"D. Cross-Model Concordance of the Synovial Inflammatory Module (r = {r_cc[0]:.3f})",
                  loc="left", pad=8)
    axD.legend(loc="upper left", frameon=True, fontsize=7.4)
    axD.grid(alpha=0.20)

    out_png = os.path.join(SUPP_DIR, "FigureS4_Perturbation_Validation.png")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[OK] Figure S4 -> {out_png}")
    print(f"[OK] Cross-model module concordance r = {r_cc[0]:.4f}, P = {r_cc[1]:.3e}")
    return r_cc


def main():
    core_df, gsea_df, up, dn, cc = build_tables()

    p1 = os.path.join(PERT, "Table_S23_core_gene_perturbation.csv")
    p2 = os.path.join(PERT, "Table_S23b_module_gsea_and_cellcycle_sensitivity.csv")
    core_df.to_csv(p1, index=False)
    gsea_df.to_csv(p2, index=False)
    print(f"[OK] Table S23  -> {p1} ({len(core_df)} rows)")
    print(f"[OK] Table S23b -> {p2} ({len(gsea_df)} rows)")

    r = make_fig_s4(core_df, gsea_df, up, dn)

    print("\n--- Core-gene highlights ---")
    for ds in DATASETS:
        sub = core_df[core_df["Contrast"] == ds["label"]].set_index("Gene")
        print(f"\n{ds['short']}:")
        for g in ("SLC39A8", "NFIC", "MMP3", "MMP13", "ADAMTS5", "SOX9", "COL2A1", "ACAN",
                  "TCF7L1", "TLR4", "CEBPB", "SPP1", "S100A9", "KLF4", "MTF1"):
            if g in sub.index:
                r0 = sub.loc[g]
                print(f"  {g:9s} log2FC={r0['log2FC']:+7.3f}  P={r0['P_value']:.4g}  "
                      f"FDR={r0['FDR_BH']:.4g}  {'sig' if r0['Significant_FDR_0.05'] else 'ns'}")

    print("\n--- Module GSEA (full vs cell-cycle depleted) ---")
    for _, r0 in gsea_df.iterrows():
        print(f"{r0['Contrast']:22s} {r0['Gene_Set']:26s} {r0['Analysis']:22s} "
              f"n={r0['N_Genes_in_Set']:4d} NES={r0['NES']:+7.3f} FDR={r0['FDR_q']:.4f} "
              f"{'CC' if r0['Direction_Concordant_With_Discovery'] else 'DISCORDANT'}")


if __name__ == "__main__":
    main()
