
import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(ROOT, "manuscript_figures")
SUP = os.path.join(ROOT, "supplementary_materials")
TIF = os.path.join(ROOT, "submission_package", "02_Figures")

import nature_style as ns
MM = ns.MM
ns.apply_style()
C = ns.C


def make():
    shap = pd.read_csv(os.path.join(RES, "stage3/stage3_shap_lasso_ra_vs_normal.csv"), index_col=0)
    summ = pd.read_csv(os.path.join(RES, "stage3/stage3_shap_summary.csv")).set_index("gene")
    expr = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_expr.csv.gz"), index_col=0)
    summ = summ[summ["coef"].abs() > 1e-8].sort_values("mean_abs_shap", ascending=False)
    genes = summ.index.tolist()
    X = expr.loc[genes, shap.index].T.values.astype(float)
    Z = (X - X.mean(0)) / (X.std(0) + 1e-8)
    rng = np.random.default_rng(7)
    order = genes[::-1]

    fig = plt.figure(figsize=(88 * MM, 62 * MM))
    ax = fig.add_axes([0.20, 0.16, 0.52, 0.70])
    axb = fig.add_axes([0.745, 0.16, 0.12, 0.70])
    norm = Normalize(vmin=-2.2, vmax=2.2)
    for k, g in enumerate(order):
        ax.scatter(shap[g].values, k + rng.uniform(-0.26, 0.26, len(shap)),
                   c=Z[:, genes.index(g)], cmap="coolwarm", norm=norm,
                   s=2.4, lw=0, alpha=0.9, rasterized=True, zorder=3)
    ax.axvline(0, color="#7C848C", lw=0.5, zorder=1)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=5.0)
    for t in ax.get_yticklabels():
        if t.get_text() in ("S100A9", "SLC39A8"):
            t.set_fontweight("bold")
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_xlabel("SHAP value (RA-like vs normal)", fontsize=6.2)
    ns.soft_grid(ax, "x")
    axb.barh(range(len(order)), summ.loc[order, "mean_abs_shap"].values, height=0.62,
             color="#4C6E8A", alpha=0.85, lw=0)
    axb.set_yticks([]); axb.set_ylim(-0.7, len(order) - 0.3)
    axb.set_xlabel("mean |SHAP|", fontsize=4.6, labelpad=1)
    axb.tick_params(labelsize=4.2, length=1.2, width=0.35, pad=1)
    for s in ("top", "right", "left"):
        axb.spines[s].set_visible(False)
    fig.text(0.105, 0.905, "colour = standardised feature value (blue low, red high)",
             fontsize=4.4, color=C["mid"], va="bottom")
    fig.text(0.02, 0.945, "S14", fontsize=8.2, fontweight="bold", color=C["ink"], va="bottom")
    fig.text(0.105, 0.948, "Model attribution of the core-hub classifier", fontsize=6.6,
             fontweight="bold", color=C["ink"], va="bottom")
    fig.text(0.02, 0.015, "L1 logistic model, 289 candidate genes, 192 samples "
             "(164 RA-like / 28 normal), 10-fold CV AUC 0.995, 14 non-zero features",
             fontsize=4.2, color=C["mid"])

    for d in (OUT, SUP, TIF):
        os.makedirs(d, exist_ok=True)
        fig.savefig(os.path.join(d, "FigureS14_SHAP_LASSO.png"), dpi=600)
    plt.close(fig)
    print("saved S14")


if __name__ == "__main__":
    make()
