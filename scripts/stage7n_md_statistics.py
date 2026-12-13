"""Stage 7n: statistical strengthening of the 20-ns membrane MD endpoints.

Reads the existing per-frame CSVs (mm_energy.csv, ligand_retention.csv) and reports
block-averaged SEM, integrated autocorrelation time / effective sample size,
Wilson confidence intervals for pore-contact occupancy, and R1-vs-R2 consistency.
No new physics; no new approximation.
"""
import os
import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ANA = os.path.join(ROOT, "results", "md", "analysis")
OUT = ANA

SYSTEMS = [
    ("TasquinimodFL", "Tasquinimod", 1),
    ("TasquinimodFL_R2", "Tasquinimod", 2),
    ("MeloxicamFL", "Meloxicam", 1),
    ("MeloxicamFL_R2", "Meloxicam", 2),
    ("DeferasiroxFL", "Deferasirox", 1),
    ("DeferasiroxFL_R2", "Deferasirox", 2),
]
BLOCKS = 5


def integrated_autocorr(x):
    """Geyer initial-positive-sequence estimate of the statistical inefficiency g."""
    x = np.asarray(x, float)
    n = x.size
    d = x - x.mean()
    var = np.dot(d, d) / n
    if var <= 0:
        return 1.0, 0.0
    acf = np.array([np.dot(d[: n - k], d[k:]) / (n - k) / var for k in range(n)])
    g, k = 1.0, 1
    while k + 1 < n:
        pair = acf[k] + acf[k + 1]
        if pair < 0:
            break
        g += 2.0 * pair * (1.0 - k / n)
        k += 2
    return max(g, 1.0), k


def block_sem(x, nblocks=BLOCKS):
    x = np.asarray(x, float)
    idx = np.array_split(np.arange(x.size), nblocks)
    means = np.array([x[i].mean() for i in idx])
    return means.std(ddof=1) / np.sqrt(nblocks), means


def wilson(k, n, z=1.959964):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    denom = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return centre - half, centre + half


rows, contact_rows, block_rows = [], [], []
for name, lig, rep in SYSTEMS:
    me = pd.read_csv(os.path.join(ANA, name, "mm_energy.csv"))
    rt = pd.read_csv(os.path.join(ANA, name, "ligand_retention.csv"))
    e = me["e_mm_kjmol"].to_numpy(float)
    dt = float(me["time_ns"].iloc[1] - me["time_ns"].iloc[0])
    g, trunc = integrated_autocorr(e)
    sess = e.std(ddof=1) / np.sqrt(e.size)
    bsem, bmeans = block_sem(e)
    rows.append(dict(system=name, ligand=lig, replica=rep, n_frames=e.size,
                     span_ns=float(me["time_ns"].iloc[-1] - me["time_ns"].iloc[0]),
                     e_mm_mean=e.mean(), e_mm_sd=e.std(ddof=1), sem_naive=sess,
                     sem_block=bsem, g_ineff=g, n_eff=e.size / g,
                     tcorr_ns=0.5 * g * dt, lj_mean=me["e_lj_kjmol"].mean(),
                     coul_mean=me["e_coul_kjmol"].mean()))
    for i, m in enumerate(bmeans):
        block_rows.append(dict(system=name, ligand=lig, replica=rep, block=i + 1,
                               t_start_ns=i * 20.0 / BLOCKS, e_mm_mean=m))

    nc = rt["n_pore_contacts"].to_numpy(int)
    n = nc.size
    for thr in (1, 2):
        k = int((nc >= thr).sum())
        lo, hi = wilson(k, n)
        contact_rows.append(dict(system=name, ligand=lig, replica=rep, threshold=thr,
                                 frames_with=k, frames_total=n, fraction=k / n,
                                 wilson_lo=lo, wilson_hi=hi))

df = pd.DataFrame(rows)
pd.DataFrame(block_rows).to_csv(os.path.join(OUT, "mm_energy_blocks.csv"), index=False)
pd.DataFrame(contact_rows).to_csv(os.path.join(OUT, "contact_occupancy_statistics.csv"), index=False)

print("=== per-system MM energy statistics (N=%d frames, dt=%.3f ns) ===" % (df.n_frames.iloc[0], dt))
print(df[["ligand", "replica", "e_mm_mean", "e_mm_sd", "sem_naive", "sem_block", "g_ineff", "n_eff", "tcorr_ns"]]
      .to_string(index=False, float_format=lambda v: f"{v:9.2f}"))

print("\n=== R1 vs R2 consistency (MM interaction energy, kJ/mol) ===")
rep_rows = []
for lig in ["Tasquinimod", "Meloxicam", "Deferasirox"]:
    a = df[(df.ligand == lig) & (df.replica == 1)].iloc[0]
    b = df[(df.ligand == lig) & (df.replica == 2)].iloc[0]
    diff = a.e_mm_mean - b.e_mm_mean
    se = np.hypot(a.sem_block, b.sem_block)
    # Welch on the raw frames is anti-conservative with autocorrelation -> use block-level t
    t = diff / se if se > 0 else np.nan
    dof = (a.sem_block ** 2 + b.sem_block ** 2) ** 2 / (
        a.sem_block ** 4 / (BLOCKS - 1) + b.sem_block ** 4 / (BLOCKS - 1))
    pt = 2 * stats.t.sf(abs(t), dof) if np.isfinite(t) else np.nan
    rep_rows.append(dict(ligand=lig, R1=a.e_mm_mean, R2=b.e_mm_mean, diff=diff, se_diff=se,
                         t=t, p_block_t=pt))
rep = pd.DataFrame(rep_rows)
print(rep.to_string(index=False, float_format=lambda v: f"{v:9.2f}"))

co = pd.DataFrame(contact_rows)
print("\n=== canonical pore-contact occupancy with Wilson 95% CI ===")
print(co.pivot_table(index=["ligand", "replica"], columns="threshold",
                     values=["fraction", "wilson_lo", "wilson_hi"]).to_string(float_format=lambda v: f"{v:6.3f}"))

df.to_csv(os.path.join(OUT, "mm_energy_statistics.csv"), index=False)
rep.to_csv(os.path.join(OUT, "mm_energy_replica_tests.csv"), index=False)
print("\nwrote: mm_energy_statistics.csv, mm_energy_blocks.csv, contact_occupancy_statistics.csv, mm_energy_replica_tests.csv")
