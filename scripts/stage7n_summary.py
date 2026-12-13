"""Stage 7n summary: distance, occupancy and ligand-internal-energy statistics
with block-averaged errors and replica comparison; writes a table and a figure."""
import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ANA = os.path.join(ROOT, "results", "md", "analysis")
FIG = os.path.join(ROOT, "manuscript_figures")
SYS = [("TasquinimodFL", "Tasquinimod", 1), ("TasquinimodFL_R2", "Tasquinimod", 2),
       ("MeloxicamFL", "Meloxicam", 1), ("MeloxicamFL_R2", "Meloxicam", 2),
       ("DeferasiroxFL", "Deferasirox", 1), ("DeferasiroxFL_R2", "Deferasirox", 2)]
BLOCKS = 5


def g_ineff(x):
    x = np.asarray(x, float); n = x.size; d = x - x.mean()
    var = np.dot(d, d) / n
    if var <= 0: return 1.0
    acf = np.array([np.dot(d[:n - k], d[k:]) / (n - k) / var for k in range(n)])
    g, k = 1.0, 1
    while k + 1 < n:
        pair = acf[k] + acf[k + 1]
        if pair < 0: break
        g += 2 * pair * (1 - k / n); k += 2
    return max(g, 1.0)


def block_sem(x, nb=BLOCKS):
    x = np.asarray(x, float)
    m = np.array([c.mean() for c in np.array_split(x, nb)])
    return m.std(ddof=1) / np.sqrt(nb), m


def wilson(k, n, z=1.959964):
    p = k / n; den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return c - h, c + h


rows = []
for name, lig, rep in SYS:
    d = pd.read_csv(os.path.join(ANA, name, "dynamics_stats.csv"))
    dist = d.com_to_pore_nm.to_numpy(float)
    ein = d.e_lig_internal_kjmol.to_numpy(float)
    bsem, bmeans = block_sem(dist)
    g = g_ineff(dist)
    nc = d.n_pore_contacts.to_numpy(int)
    r = dict(system=name, ligand=lig, replica=rep, n_frames=len(d),
             dist_mean=dist.mean(), dist_block_sem=bsem, dist_g=g,
             dist_neff=len(dist) / g, dist_tcorr_ns=0.5 * g * (d.time_ns.iloc[1] - d.time_ns.iloc[0]),
             e_int_mean=ein.mean(), e_int_min=ein.min(), e_int_sd=ein.std(ddof=1),
             e_int_excess=ein.mean() - ein.min(),
             n_contacts_mean=nc.mean())
    for thr in (1, 2):
        k = int((nc >= thr).sum()); lo, hi = wilson(k, len(nc))
        r[f"occ{thr}"] = k / len(nc); r[f"occ{thr}_lo"] = lo; r[f"occ{thr}_hi"] = hi
    rows.append(r)

df = pd.DataFrame(rows)
df.to_csv(os.path.join(ANA, "md_dynamics_statistics.csv"), index=False)
print(df.round(3).to_string(index=False))

print("\n=== replica comparison: ligand-COM to pore-centroid distance ===")
out = []
for lig in ["Tasquinimod", "Meloxicam", "Deferasirox"]:
    a = df[(df.ligand == lig) & (df.replica == 1)].iloc[0]
    b = df[(df.ligand == lig) & (df.replica == 2)].iloc[0]
    diff = a.dist_mean - b.dist_mean
    se = np.hypot(a.dist_block_sem, b.dist_block_sem)
    out.append(dict(ligand=lig, R1_nm=a.dist_mean, R2_nm=b.dist_mean, diff_nm=diff, se_nm=se,
                    t=diff / se if se else np.nan))
rep = pd.DataFrame(out)
print(rep.round(3).to_string(index=False))
rep.to_csv(os.path.join(ANA, "md_distance_replica_tests.csv"), index=False)

# --- figure: distance traces + occupancy with Wilson CI ---
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1.55, 1]})
ax = axes[0]
cols = {"Tasquinimod": "#1f77b4", "Meloxicam": "#2ca02c", "Deferasirox": "#d62728"}
for name, lig, rep in SYS:
    d = pd.read_csv(os.path.join(ANA, name, "dynamics_stats.csv"))
    ax.plot(d.time_ns, d.com_to_pore_nm, lw=0.9 if rep == 1 else 0.6,
            ls="-" if rep == 1 else ":", color=cols[lig], alpha=0.85,
            label=f"{lig} R{rep}")
ax.axhline(0.7, color="grey", lw=0.6, ls="--")
ax.set_xlabel("time (ns)"); ax.set_ylabel("ligand COM to pore-Cα centroid (nm)")
ax.set_title("A  Pore distance over two independent 20-ns replicas", loc="left", fontsize=10)
ax.legend(fontsize=6.5, ncol=2, frameon=False)

ax = axes[1]
ligs = ["Tasquinimod", "Meloxicam", "Deferasirox"]
xs = np.arange(len(ligs)); w = 0.36
for j, (thr, alpha) in enumerate([(1, 0.42), (2, 0.95)]):
    for i, lig in enumerate(ligs):
        for rep in (1, 2):
            row = df[(df.ligand == lig) & (df.replica == rep)].iloc[0]
            v = row[f"occ{thr}"]
            lo, hi = row[f"occ{thr}_lo"], row[f"occ{thr}_hi"]
            x = xs[i] + (rep - 1.5) * w * 0.55 + (0.0 if thr == 1 else 0.0)
            ax.bar(x, v, width=w * 0.5, color=cols[lig], alpha=alpha,
                   edgecolor="black" if thr == 2 else "none", lw=0.6)
            ax.errorbar(x, v, yerr=[[v - lo], [hi - v]], fmt="none", ecolor="k", lw=0.7, capsize=2)
ax.set_xticks(xs); ax.set_xticklabels(ligs, fontsize=8)
ax.set_ylabel("fraction of frames with ≥N pore contacts")
ax.set_title("B  Occupancy (light = ≥1, dark = ≥2), Wilson 95% CI", loc="left", fontsize=10)
ax.set_ylim(0, 1.0)
for i, lig in enumerate(ligs):
    ax.text(xs[i], 0.97, "R1 R2", ha="center", fontsize=6, color="grey")
plt.tight_layout()
out_fig = os.path.join(FIG, "FigureS8_MD_statistics.png")
plt.savefig(out_fig, dpi=300, bbox_inches="tight")
print("\nwrote", out_fig)
