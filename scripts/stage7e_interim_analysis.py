"""Stage 7e — interim trajectory analysis for the full-length systems.

The grafted model carries three structurally distinct regions, so a single global
RMSD is uninformative: the two disordered appendages (1-125, 224-296) flap while
the transmembrane scaffold is rigid. We therefore align on the TM scaffold only
and report RMSD per segment, plus per-residue RMSF and a pore clearance profile.

Outputs: results/md/analysis/<system>/interim_*.csv
         figures/interim_md_<system>.png
"""
import os
import json
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stage7_md_analysis import read_dcd, load_meta, kabsch_fit, parse_topology

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(ROOT, "results", "md")
SYSROOT = os.path.join(MD, "systems")
OUTROOT = os.path.join(MD, "analysis")
FIGDIR = os.path.join(ROOT, "figures")

# ordinal ranges in the full-length model (0-based, Cα only)
SEGMENTS = {
    "N_terminal_1_125": (0, 125),
    "TM_scaffold_126_223": (125, 223),
    "IDR_loop_224_296": (223, 296),
    "TM_scaffold_297_460": (296, 460),
}
ALIGN_SEGMENT = "TM_scaffold_297_460"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial"],
    "axes.titlesize": 11.0, "axes.titleweight": "bold",
    "axes.labelsize": 9.5, "xtick.labelsize": 8.2, "ytick.labelsize": 8.2,
    "legend.fontsize": 8.0, "axes.spines.top": False, "axes.spines.right": False,
})


def rmsd_after_fit(frame_ca, ref_ca, fit_idx, eval_idx):
    fit_idx = slice(*fit_idx) if isinstance(fit_idx, tuple) else fit_idx
    eval_idx = slice(*eval_idx) if isinstance(eval_idx, tuple) else eval_idx
    R, t = kabsch_fit(frame_ca[fit_idx], ref_ca[fit_idx])
    moved = frame_ca[eval_idx] @ R.T + t
    d = moved - ref_ca[eval_idx]
    return float(np.sqrt((d ** 2).sum(1).mean()))


def main(name, stride=2):
    d, atoms, lig = load_meta(name)
    top = parse_topology(os.path.join(d, "topology.pdb"))
    ca_idx = np.array(atoms["CA_indices"])
    ref = np.load(os.path.join(d, "positions.npy"))
    ref_ca = ref[ca_idx]

    traj = read_dcd(os.path.join(d, "production.dcd"), stride=stride)
    n_frames = traj.shape[0]
    dt_ps = 10.0 * stride
    times = np.arange(n_frames) * dt_ps / 1000.0
    print(f"[{name}] {n_frames} frames ~ {times[-1]:.2f} ns")

    rows = []
    for i in range(n_frames):
        frame_ca = traj[i][ca_idx]
        rec = {"frame": i, "time_ns": times[i]}
        for seg, (a, b) in SEGMENTS.items():
            rec[seg] = rmsd_after_fit(frame_ca, ref_ca, (a, b), (a, b))
        rec["global_all460"] = rmsd_after_fit(frame_ca, ref_ca, (0, 460), (0, 460))
        rows.append(rec)
    rmsd = pd.DataFrame(rows)

    # ---- RMSF on the aligned frame -----------------------------------------
    fit_idx = np.arange(*SEGMENTS[ALIGN_SEGMENT])
    aligned = []
    for i in range(n_frames):
        frame_ca = traj[i][ca_idx]
        R, t = kabsch_fit(frame_ca[fit_idx], ref_ca[fit_idx])
        aligned.append(frame_ca @ R.T + t)
    aligned = np.array(aligned)
    dev = aligned - aligned.mean(0)
    rmsf = np.sqrt((dev ** 2).sum(2).mean(0))
    rmsf_df = pd.DataFrame({
        "ordinal": np.arange(len(rmsf)),
        "resid": [None] * len(rmsf),
        "rmsf_nm": rmsf,
    })

    outdir = os.path.join(OUTROOT, name)
    os.makedirs(outdir, exist_ok=True)
    rmsd.to_csv(os.path.join(outdir, "interim_rmsd.csv"), index=False)
    rmsf_df.to_csv(os.path.join(outdir, "interim_rmsf.csv"), index=False)

    # ---- pore clearance along the TM axis ----------------------------------
    # Proper clearance: for a point on the bundle axis, the largest sphere that fits
    # without overlapping any atom has radius min_i(|p_i - centre| - r_vdw,i).
    # (A horizontal-slice percentile is NOT a pore radius: it ignores atoms that sit
    # off-axis and biases the profile.)
    VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "H": 1.20, "F": 1.47,
           "NA": 2.27, "CL": 1.75, "P": 1.80}
    tm_sel = np.concatenate([np.arange(*SEGMENTS["TM_scaffold_126_223"]),
                             np.arange(*SEGMENTS["TM_scaffold_297_460"])])
    prot_top = parse_topology(os.path.join(d, "topology.pdb"))
    heavy_mask = prot_top["element"] != "H"
    radii_all = np.array([VDW.get(e, 1.70) / 10.0 for e in prot_top["element"]])
    # The principal axis of the Cα cloud gives the bundle *direction*, but the axis
    # LINE must be anchored in the pore: use the centroid of the canonical
    # pore-lining residues. Anchoring at the protein centroid puts the line inside
    # the protein wall and yields meaningless negative clearances.
    PORE_IDS = {310: "CYS", 311: "ASP", 314: "HIS", 347: "HIS",
                351: "ASP", 410: "ASP", 414: "GLU"}
    pore_atoms = [i for i in range(len(prot_top["resid"]))
                  if prot_top["resid"][i] in PORE_IDS
                  and prot_top["resname"][i] == PORE_IDS[prot_top["resid"][i]]]
    print(f"[{name}] pore-lining atoms used to anchor the axis: {len(pore_atoms)}")
    prof = []
    frame_step = max(1, n_frames // 20)
    for i in range(0, n_frames, frame_step):
        frame_all = traj[i]
        tm_ca = frame_all[ca_idx][tm_sel]
        tm_ca_c = tm_ca - tm_ca.mean(0)
        _, _, Vt = np.linalg.svd(tm_ca_c, full_matrices=False)
        axis = Vt[0]
        if axis[2] < 0:
            axis = -axis
        centre = frame_all[pore_atoms].mean(0)
        for z in np.arange(-2.0, 2.01, 0.1):
            point = centre + axis * z
            d_atom = np.linalg.norm(frame_all - point, axis=1)
            clearance = float((d_atom[heavy_mask] - radii_all[heavy_mask]).min())
            prof.append((i, z, clearance))
    pore = pd.DataFrame(prof, columns=["frame", "axial_nm", "clearance_nm"])
    pore.to_csv(os.path.join(outdir, "interim_pore.csv"), index=False)

    # ---- figure -------------------------------------------------------------
    os.makedirs(FIGDIR, exist_ok=True)
    fig, ax = plt.subplots(1, 3, figsize=(16.5, 4.6))
    colors = {"N_terminal_1_125": "#94A3B8", "TM_scaffold_126_223": "#1D4ED8",
              "IDR_loop_224_296": "#DC2626", "TM_scaffold_297_460": "#0F766E"}
    for seg in SEGMENTS:
        ax[0].plot(times, rmsd[seg] * 10, lw=1.6, color=colors[seg], label=seg)
    ax[0].plot(times, rmsd["global_all460"] * 10, lw=1.2, ls="--", color="#0F172A",
               label="all 460 Cα")
    ax[0].set_xlabel("time (ns)")
    ax[0].set_ylabel("Cα RMSD (Å)")
    ax[0].set_title(f"A. {name}: segment-resolved Cα RMSD", loc="left")
    ax[0].legend(fontsize=7.0, ncol=2)
    ax[0].grid(alpha=0.2)

    ax[1].plot(np.arange(len(rmsf)), rmsf * 10, lw=1.0, color="#1D4ED8")
    ax[1].axvspan(0, 125, color="#94A3B8", alpha=0.25, label="N-terminal 1-125")
    ax[1].axvspan(223, 296, color="#DC2626", alpha=0.22, label="IDR loop 224-296")
    ax[1].set_xlabel("residue (ordinal)")
    ax[1].set_ylabel("RMSF (Å)")
    ax[1].set_title("B. Per-residue Cα RMSF", loc="left")
    ax[1].legend(fontsize=7.0)
    ax[1].grid(alpha=0.2)

    pm = pore.pivot_table(index="axial_nm", columns="frame", values="clearance_nm")
    ax[2].plot(pm.index, pm.mean(axis=1) * 10, lw=1.8, color="#B45309")
    ax[2].fill_between(pm.index, pm.quantile(0.1, axis=1) * 10,
                       pm.quantile(0.9, axis=1) * 10, color="#B45309", alpha=0.2)
    ax[2].set_xlabel("axial position along TM bundle (nm)")
    ax[2].set_ylabel("pore clearance radius (Å)")
    ax[2].set_title("C. Pore clearance profile (mean ± 10-90%)", loc="left")
    ax[2].grid(alpha=0.2)

    fig.tight_layout()
    out_fig = os.path.join(FIGDIR, f"interim_md_{name}.png")
    fig.savefig(out_fig, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[{name}] figure -> {out_fig}")
    print(rmsd.drop(columns=['frame']).describe().T[['mean', 'std']].round(3))
    return rmsd, rmsf_df, pore


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", default="ApoFL")
    ap.add_argument("--stride", type=int, default=2)
    a = ap.parse_args()
    main(a.name, a.stride)
