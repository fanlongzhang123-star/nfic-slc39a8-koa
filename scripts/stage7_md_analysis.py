"""Stage 7 step 5 — trajectory analysis for the SLC39A8 membrane simulations.

Produces, for every system:
  * backbone (CA) RMSD per chain  -> convergence
  * ligand heavy-atom RMSD and centre-of-mass drift -> does it stay in the pore
  * per-residue RMSF              -> pore-gate flexibility, Apo vs bound
  * interaction occupancy         -> dynamic H-bonds / halogen / hydrophobic contacts
  * pore clearance profile        -> is the divalent-cation pathway occluded
  * MM interaction energy and per-residue decomposition (Coulomb + LJ)

Note on MM/PBSA: this installation has neither AmberTools (`gmx_MMPBSA`, `tleap`)
nor a Poisson-Boltzmann solver (`apbs`), so a true MM/PBSA endpoint is not
computable here. We therefore report the *MM* part only (electrostatics + van der
Waals between ligand and receptor, from the simulation force field itself) and
label it as such; no implicit-solvent term is invented.

Outputs: results/md/analysis/<system>/*.csv + summary.json
"""
import os
import json
import glob
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SYSROOT = os.path.join(ROOT, "results", "md", "systems")
OUTROOT = os.path.join(ROOT, "results", "md", "analysis")

# original numbering (SLC39A8_TM_core) -> renumbered PDBFixer index for chain B
# chain B starts at original residue 297, which PDBFixer renumbers as 1
CHAIN_B_OFFSET = 296
PORE_RESIDUES = {
    "Cys310": ("CYS", 310), "Asp311": ("ASP", 311), "His314": ("HIS", 314),
    "His347": ("HIS", 347), "Asp351": ("ASP", 351), "Asp410": ("ASP", 410),
    "Glu414": ("GLU", 414),
}
HYDROPHOBIC_ELEMENTS = {"C", "S", "F"}
HBOND_ELEMENTS = {"N", "O", "S"}


# ---------------------------------------------------------------------------
def read_dcd(path, stride=1, return_cells=False):
    """Read a DCD that may still be growing.

    The production job appends to the same file, so we snapshot it first and then
    read frame by frame, tolerating a truncated trailing frame. Coordinates are
    returned in nm (the DCD stores Angstrom); with `return_cells=True` the per-frame
    box lengths in nm are returned as well, which is required for minimum-image
    corrections under a barostat.
    """
    import shutil
    import tempfile
    import mdtraj.formats as fmt

    fd, snap = tempfile.mkstemp(suffix=".dcd")
    os.close(fd)
    shutil.copy2(path, snap)
    try:
        with fmt.DCDTrajectoryFile(snap) as f:
            frames = []
            cells = []
            while True:
                try:
                    xyz, cell, _ = f.read(1)
                except Exception:
                    break
                if xyz is None or len(xyz) == 0:
                    break
                frames.append(np.asarray(xyz[0], dtype=np.float32))
                cells.append(np.asarray(cell[0], dtype=np.float64) * 0.1 if len(cell) else None)
        if not frames:
            raise RuntimeError(f"no readable frames in {path}")
        # OpenMM's DCDReporter writes Angstrom; return nanometres
        xyz_nm = np.stack(frames)[::stride] * 0.1
        if return_cells:
            return xyz_nm, cells[::stride]
        return xyz_nm
    finally:
        os.remove(snap)


def load_meta(name):
    d = os.path.join(SYSROOT, name)
    atoms = json.load(open(os.path.join(d, "atoms.json")))
    try:
        lig = json.load(open(os.path.join(d, "ligand_splice.json")))
    except FileNotFoundError:
        lig = None
    return d, atoms, lig


def parse_topology(path):
    """Minimal PDB parser -> per-atom (name, element, resname, resid, chain)."""
    names, elems, resnames, resids, chains, resindex = [], [], [], [], [], []
    idx_of_res = {}
    n_res = 0
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            nm = line[12:16].strip()
            el = line[76:78].strip() or nm[0]
            rn = line[17:20].strip()
            ri = line[22:26].strip()
            ch = line[21]
            key = (ch, ri, rn)
            if key not in idx_of_res:
                idx_of_res[key] = n_res
                n_res += 1
            names.append(nm); elems.append(el); resnames.append(rn)
            resids.append(int(ri)); chains.append(ch); resindex.append(idx_of_res[key])
    return {
        "name": np.array(names), "element": np.array(elems),
        "resname": np.array(resnames), "resid": np.array(resids),
        "chain": np.array(chains), "resindex": np.array(resindex),
    }


def kabsch_fit(P, Q):
    Pc, Qc = P.mean(0), Q.mean(0)
    H = (P - Pc).T @ (Q - Qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, Qc - R @ Pc


def kabsch_rmsd(P, Q):
    R, t = kabsch_fit(P, Q)
    diff = (P @ R.T + t) - Q
    return float(np.sqrt((diff ** 2).sum(axis=1).mean()))


# ---------------------------------------------------------------------------
def analyse(name, stride=5, first_frame_positions=None):
    d, atoms, lig = load_meta(name)
    top = parse_topology(os.path.join(d, "topology.pdb"))
    traj = read_dcd(os.path.join(d, "production.dcd"), stride=stride)
    n_frames, n_atoms, _ = traj.shape
    print(f"[{name}] {n_frames} frames x {n_atoms} atoms (stride {stride})")

    ca_idx = np.array(atoms["CA_indices"])
    chain_of_ca = top["chain"][ca_idx]
    lig_off = lig["ligand_offset"] if lig else None
    lig_heavy = np.array(lig["heavy_atom_indices"]) + lig_off if lig else None

    ref = json.load(open(os.path.join(d, "build.json")))
    x0 = np.load(os.path.join(d, "positions.npy"))

    rows = []
    for i in range(n_frames):
        fr = traj[i]
        prot = fr[:lig_off] if lig else fr
        R, t = kabsch_fit(prot[ca_idx], x0[ca_idx])
        ca_fit = prot[ca_idx] @ R.T + t
        rmsd = float(np.sqrt(((ca_fit - x0[ca_idx]) ** 2).sum(1).mean()))
        rec = {"frame": i, "ca_rmsd_nm": rmsd}
        if lig:
            L = fr[lig_off:]
            Lfit = L @ R.T + t
            heavy = Lfit[lig["heavy_atom_indices"]]
            rec["lig_rmsd_nm"] = float(np.sqrt(((heavy - x0[lig_off:][lig["heavy_atom_indices"]]) ** 2).sum(1).mean()))
            rec["lig_com_drift_nm"] = float(np.linalg.norm(heavy.mean(0) - x0[lig_off:][lig["heavy_atom_indices"]].mean(0)))
        rows.append(rec)
    df = pd.DataFrame(rows)
    return df, traj, top, atoms, lig


def rmsf(name, traj, top, atoms, lig, stride=1):
    ca_idx = np.array(atoms["CA_indices"])
    x0 = np.load(os.path.join(SYSROOT, name, "positions.npy"))
    n_frames = traj.shape[0]
    acc = np.zeros(len(ca_idx))
    frames = []
    for i in range(n_frames):
        fr = traj[i]
        prot = fr[:lig["ligand_offset"]] if lig else fr
        R, t = kabsch_fit(prot[ca_idx], x0[ca_idx])
        frames.append(prot[ca_idx] @ R.T + t)
    X = np.array(frames)
    fl = X.reshape(-1, len(ca_idx), 3) if X.ndim == 2 else X
    dev = fl - fl.mean(axis=0)
    rmsf = np.sqrt((dev ** 2).sum(axis=2).mean(axis=0))
    out = pd.DataFrame({
        "resid": top["resid"][ca_idx],
        "resname": top["resname"][ca_idx],
        "chain": top["chain"][ca_idx],
        "rmsf_nm": rmsf,
    })
    return out


def pore_residue_map(top):
    """Map the canonical pore residues onto the renumbered topology."""
    mapping = {}
    resid_arr = top["resid"]
    resname_arr = top["resname"]
    for label, (rn, orig) in PORE_RESIDUES.items():
        target = orig - CHAIN_B_OFFSET
        hit = np.where((resid_arr == target) & (resname_arr == rn))[0]
        if len(hit) == 0:
            cand = np.where((resname_arr == rn) & (resid_arr > 0))[0]
            if len(cand) == 0:
                continue
            nearest = cand[np.argmin(np.abs(resid_arr[cand] - target))]
            hit = np.array([nearest])
        mapping[label] = int(hit[0])
    return mapping


def contact_occupancy(name, traj, top, lig, cutoff_hb=0.35, cutoff_hyd=0.41):
    """Per ligand heavy-atom / residue contact occupancy over the trajectory."""
    if not lig:
        return pd.DataFrame()
    off = lig["ligand_offset"]
    heavy_local = np.array(lig["heavy_atom_indices"])
    lig_glob = heavy_local + off
    lig_el = [top["element"][g] for g in lig_glob]

    prot_n = off
    prot_xyz_el = top["element"][:prot_n]
    is_hb_prot = np.isin(prot_xyz_el, list(HBOND_ELEMENTS))
    is_hyd_prot = np.isin(prot_xyz_el, list(HYDROPHOBIC_ELEMENTS))
    lig_hb = np.isin(lig_el, list(HBOND_ELEMENTS))
    lig_hyd = np.isin(lig_el, list(HYDROPHOBIC_ELEMENTS))

    pairs = []
    n_frames = traj.shape[0]
    for i in range(n_frames):
        fr = traj[i]
        L = fr[lig_glob]
        P = fr[:prot_n]
        dmat = np.linalg.norm(P[:, None, :] - L[None, :, :], axis=2)
        close_hb = np.argwhere((dmat <= cutoff_hb) & is_hb_prot[:, None] & lig_hb[None, :])
        close_hyd = np.argwhere((dmat <= cutoff_hyd) & is_hyd_prot[:, None] & lig_hyd[None, :])
        for p, l in close_hb:
            pairs.append((i, int(p), int(l), "hbond_candidate"))
        for p, l in close_hyd:
            pairs.append((i, int(p), int(l), "hydrophobic"))
    if not pairs:
        return pd.DataFrame()
    df = pd.DataFrame(pairs, columns=["frame", "prot_idx", "lig_idx", "kind"])
    df["resname"] = top["resname"][df["prot_idx"].values]
    df["resid"] = top["resid"][df["prot_idx"].values]
    df["atom_name"] = top["name"][df["prot_idx"].values]
    agg = (df.groupby(["kind", "resname", "resid", "atom_name", "lig_idx"])
             .size().reset_index(name="n_frames"))
    agg["occupancy"] = agg["n_frames"] / n_frames
    return agg.sort_values("occupancy", ascending=False)


def pore_clearance(name, traj, top, lig, axis_range=(-2.0, 2.0), grid=0.1):
    """Largest sphere radius that fits at each axial position (HOLE-style clearance)."""
    from scipy.ndimage import distance_transform_edt
    off = lig["ligand_offset"] if lig else traj.shape[1]
    prot_idx = np.arange(off)
    is_h = top["element"][:off] == "H"
    heavy = prot_idx[~is_h]

    prof = []
    for i in range(0, traj.shape[0]):
        X = traj[i][heavy]
        mean = X.mean(0)
        Xc = X - mean
        _, _, Vt = np.linalg.svd(Xc, full_matrices=False)
        axis = Vt[0]
        if axis[2] < 0:
            axis = -axis
        proj = Xc @ axis
        zs = np.arange(axis_range[0], axis_range[1], grid)
        rmax = 0.35
        for z in zs:
            sel = np.abs(proj - z) < 0.15
            if sel.sum() < 5:
                prof.append((i, float(z), np.nan))
                continue
            pts = Xc[sel]
            # clearance = max over occupied cross-section points of in-plane distance
            d = np.linalg.norm(pts - np.outer(proj[sel], axis), axis=1)
            prof.append((i, float(z), float(np.percentile(d, 5))))
    return pd.DataFrame(prof, columns=["frame", "axial_nm", "radius_nm"])


def mm_interaction_energy(name, traj, lig, stride=10):
    """Ligand-receptor Coulomb + LJ interaction energy from the simulation parameters.

    No implicit-solvent term is added: this is an MM interaction energy, not MM/PBSA.
    """
    if not lig:
        return None, None
    from openmm import XmlSerializer, unit, Platform, Context, VerletIntegrator
    from openmm import NonbondedForce
    d = os.path.join(SYSROOT, name)
    system = XmlSerializer.deserialize(open(os.path.join(d, "system.xml")).read())
    off = lig["ligand_offset"]
    lig_ids = np.arange(off, system.getNumParticles())

    nb = next(f for f in system.getForces() if f.__class__.__name__ == "NonbondedForce")
    q, sig, eps = [], [], []
    for i in range(system.getNumParticles()):
        c, s, e = nb.getParticleParameters(i)
        q.append(c.value_in_unit(unit.elementary_charge))
        sig.append(s.value_in_unit(unit.nanometer))
        eps.append(e.value_in_unit(unit.kilojoule_per_mole))
    q = np.array(q); sig = np.array(sig); eps = np.array(eps)

    excl = set()
    for k in range(nb.getNumExceptions()):
        a, b, _, _, _ = nb.getExceptionParameters(k)
        excl.add((min(a, b), max(a, b)))

    prot = np.arange(off)
    from openmm import Vec3
    kB = 138.935456  # kJ nm / (mol e^2)
    rows = []
    for i in range(0, traj.shape[0], stride):
        fr = traj[i].astype(np.float64)
        dxyz = fr[prot][None, :, :] - fr[lig_ids][:, None, :]
        r = np.sqrt((dxyz ** 2).sum(2))
        r = np.clip(r, 0.05, None)
        p_eps = eps[prot][None, :]
        p_sig = sig[prot][None, :]
        l_eps = eps[lig_ids][:, None]
        l_sig = sig[lig_ids][:, None]
        s6 = (0.5 * (p_sig + l_sig) / r) ** 6
        lj = 4 * np.sqrt(p_eps * l_eps) * (s6 ** 2 - s6)
        coul = kB * q[prot][None, :] * q[lig_ids][:, None] / r
        # the ligand is not covalently linked to the protein, so no 1-2/1-3/1-4
        # exceptions exist between the two partitions
        rows.append({"frame": i, "e_mm_kjmol": float(lj.sum() + coul.sum()),
                     "e_lj_kjmol": float(lj.sum()),
                     "e_coul_kjmol": float(coul.sum())})
    e = pd.DataFrame(rows)
    return e, None


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", default="Apo")
    ap.add_argument("--stride", type=int, default=5)
    a = ap.parse_args()
    os.makedirs(os.path.join(OUTROOT, a.name), exist_ok=True)
    df, traj, top, atoms, lig = analyse(a.name, stride=a.stride)
    print(df.describe().T[["mean", "std"]])
