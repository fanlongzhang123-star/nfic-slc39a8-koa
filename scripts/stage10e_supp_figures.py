"""Supplementary figures S11 (protein-level spatial validation) and
S12 (null calibration of the exploratory classifier)."""
import os, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
HARD = os.path.join(RES, "hardening")
FIG = os.path.join(ROOT, "manuscript_figures")
SUPP = os.path.join(ROOT, "supplementary_materials")
os.makedirs(FIG, exist_ok=True); os.makedirs(SUPP, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.titlesize": 10.5, "axes.titleweight": "bold",
    "axes.labelsize": 9.0, "xtick.labelsize": 8.0, "ytick.labelsize": 8.0,
    "legend.fontsize": 7.6, "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "white", "savefig.facecolor": "white",
})

def save(fig, name):
    p1 = os.path.join(FIG, name)
    fig.savefig(p1, dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(SUPP, name), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("saved", name)

# ---------------- S11 ----------------
pairs = pd.read_csv(os.path.join(HARD, "protein_pairs.csv"))
prot = pd.read_csv(os.path.join(HARD, "protein_spatial_PXD062696.csv"))

fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.1),
                         gridspec_kw={"width_ratios": [1.0, 1.0, 1.25]})
for ax, gene, title in [(axes[0], "NFIC", "A. NFIC protein: lining vs sublining"),
                        (axes[1], "S100A9", "B. S100A9 protein: lining vs sublining")]:
    d = pairs[pairs.gene == gene]
    wide = d.pivot_table(index="patient", columns="layer", values="log2", aggfunc="mean").dropna()
    for _, r in wide.iterrows():
        ax.plot([0, 1], [r["S"], r["L"]], color="#CBD5E1", lw=1.4, zorder=1)
    ax.scatter(np.zeros(len(wide)), wide["S"], s=42, color="#0EA5E9", zorder=3, label="Sublining")
    ax.scatter(np.ones(len(wide)), wide["L"], s=42, color="#DC2626", zorder=3, label="Lining")
    t, p = stats.ttest_rel(wide["L"], wide["S"])
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Sublining", "Lining"])
    ax.set_xlim(-0.35, 1.35)
    ax.set_ylabel("log$_2$ DIA intensity")
    ax.set_title(title, loc="left")
    ax.text(0.03, 0.04, f"n = {len(wide)} paired sections\nmean log$_2$ diff = {wide['L'].sub(wide['S']).mean():+.2f}\npaired t = {t:+.2f}, P = {p:.4f}",
            transform=ax.transAxes, fontsize=7.6, va="bottom",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#94A3B8", lw=0.7))
    ax.legend(loc="upper left", frameon=False)
    ax.grid(alpha=0.2, axis="y")

ax = axes[2]
order = ["COL2A1", "NFIC", "S100A9", "MMP3", "TFRC", "MMP1", "ADAMTS5", "SLC39A8"]
vals = []
for g in order:
    row = prot[prot.gene == g]
    vals.append(int(row.n_quant.iloc[0]) if len(row) else 0)
colors = ["#DC2626" if g == "SLC39A8" else "#334155" for g in order]
y = np.arange(len(order))[::-1]
ax.barh(y, vals, color=colors, height=0.62)
for yp, g, v in zip(y, order, vals):
    ax.text(v + 0.4, yp, ("not detected" if v == 0 else str(v)), va="center", fontsize=7.6,
            color="#DC2626" if v == 0 else "#0F172A")
ax.set_yticks(y); ax.set_yticklabels(order, fontsize=8)
ax.set_xlim(0, 27)
ax.set_xlabel("Sections with a quantified protein (of 24)")
ax.set_title("C. Protein detection in RA synovium (PXD062696)", loc="left")
ax.grid(alpha=0.2, axis="x")
fig.suptitle("Protein-level spatial validation of the NFIC-S100A9 axis in human RA synovium",
             fontsize=11.2, fontweight="bold", y=1.03)
save(fig, "FigureS11_Protein_Spatial_Validation.png")

# ---------------- S12 ----------------
null = json.load(open(os.path.join(HARD, "null_calibration.json")))
arr = np.load(os.path.join(HARD, "rand_pair_auc.npy"), allow_pickle=True).item()
perm = np.load(os.path.join(HARD, "rand_pair_auc.npy"), allow_pickle=True).item() if False else None
labels = {"GSE89408_OA_internal": "GSE89408 OA\n(internal)", "GSE77298_RA": "GSE77298 RA",
          "GSE82107_KOA": "GSE82107 KOA", "GSE114007_cartilage": "GSE114007 cartilage"}
fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.2))
rng = np.random.default_rng(11)
for ax, key, title in [(axes[0], "random_pair", "A. Random 2-gene pairs (n = 500)"),
                       (axes[1], "label_perm", "B. Label permutation (n = 200)")]:
    for i, k in enumerate(labels):
        if key == "random_pair":
            v = np.array(arr[k]); p = null["random_pair"][k]["p_emp"]
        else:
            perm_store = np.load(os.path.join(HARD, "label_perm_auc.npy"), allow_pickle=True).item()
            v = np.array(perm_store[k])
            p = null["label_perm"][k]["p_emp"]
        if len(v) == 0:
            v = np.array([null["label_perm"][k]["mean"]])
        ax.scatter(np.full(len(v), i) + rng.uniform(-0.16, 0.16, len(v)), v, s=5,
                   color="#94A3B8", alpha=0.45, lw=0)
        ax.scatter([i], [null[key.replace("_perm", "_perm")][k]["obs"]], marker="D", s=48,
                   color="#DC2626", zorder=5)
        ax.text(i, 1.02, "P = " + format(p, ".2f"), ha="center", fontsize=7.4, color="#7F1D1D")
    ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels.values(), fontsize=7.4)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("External AUC")
    ax.set_title(title, loc="left")
    ax.grid(alpha=0.2, axis="y")
fig.suptitle("Null calibration of the exploratory 2-gene classifier (red diamonds: observed)",
             fontsize=11.0, fontweight="bold", y=1.02)
save(fig, "FigureS12_Classifier_Null_Calibration.png")
