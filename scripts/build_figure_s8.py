
import sys, shutil, os
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "Arial", "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 13, "axes.titleweight": "bold", "axes.labelsize": 12,
                     "xtick.labelsize": 11.5, "ytick.labelsize": 11.5, "legend.fontsize": 10})

D1 = pd.read_csv("results/md/analysis/ligand_pore_distance.csv")
D2 = pd.read_csv("results/md/analysis/ligand_pore_distance_replica.csv")
OCC = pd.read_csv("results/md/analysis/contact_occupancy_statistics.csv")

COL = {"Tasquinimod": "#1f77b4", "Meloxicam": "#d62728", "Deferasirox": "#2ca02c"}
fig = plt.figure(figsize=(11.2, 4.3))
gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.28)

ax = fig.add_subplot(gs[0, 0])
for lig, c in COL.items():
    d = D1[D1.ligand == lig]
    ax.plot(d.t_ns, d.d_pore_nm, color=c, lw=1.6, label=f"{lig} R1")
    d = D2[D2.ligand == lig]
    ax.plot(d.t_ns, d.d_pore_nm, color=c, lw=1.3, ls=":", alpha=0.9, label=f"{lig} R2")
ax.axhline(0.7, ls="--", color="#6B7280", lw=1.0)
ax.set_xlim(0, 20); ax.set_xlabel("time (ns)"); ax.set_ylabel("ligand COM to pore-Cα centroid (nm)")
ax.set_title("A  Pore distance over two independent 20-ns replicas", loc="left")
ax.legend(ncol=3, fontsize=9.0, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.20))
ax.grid(alpha=0.22)

ax2 = fig.add_subplot(gs[0, 1])
ligs = ["Tasquinimod", "Meloxicam", "Deferasirox"]
xs = np.arange(3)
offs = [-0.27, -0.09, 0.09, 0.27]
for i, lig in enumerate(ligs):
    for k, (rep, thr, alpha) in enumerate([(1, 1, 0.45), (1, 2, 0.95), (2, 1, 0.45), (2, 2, 0.95)]):
        row = OCC[(OCC.ligand == lig) & (OCC.replica == rep) & (OCC.threshold == thr)].iloc[0]
        ax2.bar(xs[i] + offs[k], row.fraction, width=0.17, color=COL[lig], alpha=alpha,
                edgecolor="#4B5563", lw=0.6,
                yerr=[[row.fraction - row.wilson_lo], [row.wilson_hi - row.fraction]],
                capsize=2.5, error_kw=dict(lw=1.0, ecolor="#374151"))
    ax2.text(xs[i] - 0.18, 0.99, "R1", ha="center", va="top", fontsize=9, color="#374151")
    ax2.text(xs[i] + 0.18, 0.99, "R2", ha="center", va="top", fontsize=9, color="#374151")
ax2.set_xticks(xs); ax2.set_xticklabels(ligs, fontsize=11, fontweight="bold")
ax2.set_ylim(0, 1.02); ax2.set_ylabel("fraction of frames")
ax2.set_title("B  Occupancy (light = ≥1, dark = ≥2), Wilson 95% CI", loc="left")
ax2.grid(axis="y", alpha=0.22)

fig.tight_layout()
shutil.copy2("supplementary_materials/FigureS8_MD_statistics.png", "supplementary_materials/_FigureS8_prev.png")
fig.savefig("supplementary_materials/FigureS8_MD_statistics.png", dpi=300, bbox_inches="tight", facecolor="white")
print("saved S8", os.path.getsize("supplementary_materials/FigureS8_MD_statistics.png"))
