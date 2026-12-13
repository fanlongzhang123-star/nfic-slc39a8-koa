import os
import subprocess
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from rdkit import Chem
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

DOCK_DIR = r"d:\Antigravity-------01\ra_koa_study\results\docking"
OUT_DIR = os.path.join(DOCK_DIR, "poses")
PLIP_DIR = os.path.join(DOCK_DIR, "plip")
FIG_DIR = r"d:\Antigravity-------01\ra_koa_study\figures"
REC_PDB = os.path.join(DOCK_DIR, "SLC39A8_TM_core.pdb")
REC_H_PDB = os.path.join(DOCK_DIR, "SLC39A8_TM_core_H.pdb")

res_df = pd.read_csv(os.path.join(DOCK_DIR, "slc39a8_vina_screening_results.csv"))
print("=== Top 15 AutoDock Vina Hits on SLC39A8 Pore ===")
print(res_df.head(15)[["Name", "Category", "Vina_Affinity_kcal", "Ligand_Efficiency", "QED", "MW", "LogP", "Lipinski_Viol"]].round(3).to_string(index=False))

# Protonate receptor at pH 7.4 with explicit hydrogens for D-H...A geometry
subprocess.run(["obabel", REC_PDB, "-O", REC_H_PDB, "-p", "7.4"], check=True, capture_output=True)

parser = PDBParser(QUIET=True)
rec_struct = parser.get_structure("rec", REC_PDB)[0]
ch = list(rec_struct.get_chains())[0]

# Parse protonated receptor atoms for explicit donor/acceptor geometry
rec_atoms = []
for l in open(REC_H_PDB):
    if l.startswith("ATOM"):
        aname = l[12:16].strip()
        rname = l[17:20].strip()
        rnum = int(l[22:26])
        el = (l[76:78].strip() or aname[0]).upper()
        xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        rec_atoms.append({"res": f"{rname}{rnum}", "rnum": rnum, "rname": rname, "aname": aname, "el": el, "xyz": xyz})
rdf = pd.DataFrame(rec_atoms)

rec_donors = []     # (res, rnum, d_name, d_xyz, h_xyz)
rec_acceptors = []  # (res, rnum, a_name, a_xyz, el)
for res, grp in rdf.groupby("res"):
    hs = grp[grp["el"] == "H"]
    heavies = grp[grp["el"] != "H"]
    for _, ha in heavies.iterrows():
        if ha["el"] in ("N", "O", "S"):
            attached_h = [h["xyz"] for _, h in hs.iterrows() if np.linalg.norm(ha["xyz"] - h["xyz"]) <= 1.25]
            for hxyz in attached_h:
                rec_donors.append((res, int(ha["rnum"]), ha["aname"], ha["xyz"], hxyz))
            deg = len(attached_h) + sum(
                1 for _, oa in heavies.iterrows()
                if oa["aname"] != ha["aname"] and np.linalg.norm(ha["xyz"] - oa["xyz"]) <= 1.95
            )
            # Exclude quaternary ammonium / protonated Lys and backbone amide N from acceptors
            is_acc = not (ha["el"] == "N" and (deg >= 4 or (ha["aname"] == "N" and deg >= 3)))
            if is_acc:
                rec_acceptors.append((res, int(ha["rnum"]), ha["aname"], ha["xyz"], ha["el"]))

# Canonical ZIP8 pore residues (EEXPHEXGD + TM4 + TM6 + TM7)
pore_set = {310, 311, 314, 315, 318, 342, 343, 344, 347, 348, 351, 369, 410, 414}
hb_els = {"N", "O", "S"}
hal_els = {"F", "CL", "BR", "I"}

top_names = res_df.head(12)["SafeName"].tolist()
for ref in ["Doxycycline", "TPEN", "D_penicillamine"]:
    if ref not in top_names and ref in res_df["SafeName"].values:
        top_names.append(ref)

inter_rows = []
for snm in top_names:
    out_pq = os.path.join(OUT_DIR, f"{snm}_out.pdbqt")
    lig_sdf = os.path.join(PLIP_DIR, f"{snm}_mode1.sdf")
    lig_pdb = os.path.join(PLIP_DIR, f"{snm}_mode1.pdb")
    subprocess.run(["obabel", out_pq, "-O", lig_sdf, "-f", "1", "-l", "1"], check=True, capture_output=True)

    mol = Chem.MolFromMolFile(lig_sdf, removeHs=False, sanitize=False)
    mol.UpdatePropertyCache(strict=False)
    conf = mol.GetConformer()

    # Assign unique PDB atom names and export clean PDB with explicit hydrogens
    el_counts = {}
    atom_names = []
    for a in mol.GetAtoms():
        sym = a.GetSymbol().upper()
        el_counts[sym] = el_counts.get(sym, 0) + 1
        aname = f"{sym}{el_counts[sym]}"[:4]
        atom_names.append(aname)
        mi = Chem.AtomPDBResidueInfo()
        mi.SetName(aname.ljust(4))
        mi.SetResidueName("LIG")
        mi.SetResidueNumber(999)
        mi.SetChainId("Z")
        mi.SetIsHeteroAtom(True)
        a.SetMonomerInfo(mi)
    Chem.MolToPDBFile(mol, lig_pdb)

    lig_heavies = []
    lig_donors = []
    lig_acceptors = []
    lig_halogens = []
    for a in mol.GetAtoms():
        idx = a.GetIdx()
        sym = a.GetSymbol().upper()
        xyz = np.array(conf.GetAtomPosition(idx))
        aname = atom_names[idx]
        if sym != "H":
            lig_heavies.append((aname, sym, xyz))
        if sym in hal_els:
            lig_halogens.append((aname, sym, xyz))
        elif sym in hb_els:
            hs_nbr = [nb for nb in a.GetNeighbors() if nb.GetSymbol().upper() == "H"]
            for h_nb in hs_nbr:
                lig_donors.append((aname, xyz, np.array(conf.GetAtomPosition(h_nb.GetIdx()))))
            fc = a.GetFormalCharge()
            deg = a.GetTotalDegree()
            if not (sym == "N" and (fc > 0 or deg >= 4)) and not (sym == "O" and fc > 0):
                lig_acceptors.append((aname, xyz, sym))

    # 1. Strict Geometric Classical H-Bonds: D-A <= 3.50 A and angle(D-H...A) >= 120 deg, genuine donor/acceptor
    hbonds = []
    da_subopt = []
    for res, rnum, dnm, d_xyz, h_xyz in rec_donors:
        for anm, a_xyz, _ in lig_acceptors:
            d_da = float(np.linalg.norm(d_xyz - a_xyz))
            if d_da <= 3.50:
                v1 = d_xyz - h_xyz
                v2 = a_xyz - h_xyz
                ang = float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12), -1.0, 1.0))))
                if ang >= 120.0:
                    hbonds.append((res, rnum, dnm, anm, d_da, ang))
                else:
                    da_subopt.append((res, rnum, dnm, anm, d_da, ang))

    for dnm, d_xyz, h_xyz in lig_donors:
        for res, rnum, anm, a_xyz, _ in rec_acceptors:
            d_da = float(np.linalg.norm(d_xyz - a_xyz))
            if d_da <= 3.50:
                v1 = d_xyz - h_xyz
                v2 = a_xyz - h_xyz
                ang = float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12), -1.0, 1.0))))
                if ang >= 120.0:
                    hbonds.append((res, rnum, anm, dnm, d_da, ang))
                else:
                    da_subopt.append((res, rnum, anm, dnm, d_da, ang))

    # 2. Halogen / Polar contacts (C-F...O/N/S, Cl/Br...O/N/S <= 3.50 A) + Hydrophobic + Pore Contacts
    hal_contacts = []
    hydrophobic = set()
    polar_pore = set()
    for r in ch.get_residues():
        rnum = r.id[1]
        rname = r.get_resname()
        res_lbl = f"{rname}{rnum}"
        min_d = np.inf
        for a in r.get_atoms():
            el_r = (a.element or a.get_name()[0]).upper()
            if el_r == "H":
                continue
            c_r = a.get_coord()
            for la_nm, el_l, c_l in lig_heavies:
                d = float(np.linalg.norm(c_r - c_l))
                if d < min_d:
                    min_d = d
                if el_r == "C" and el_l == "C" and d <= 4.10:
                    hydrophobic.add(res_lbl)
                if el_r in hb_els and el_l in hal_els and d <= 3.50:
                    hal_contacts.append((res_lbl, a.get_name(), la_nm, d))
        if rnum in pore_set and min_d <= 4.20:
            polar_pore.add(res_lbl)

    # Deduplicate H-bonds per residue keeping shortest D-A distance
    hb_by_res = {}
    for rn, rnum, ra, la, d, ang in hbonds:
        if rn not in hb_by_res or d < hb_by_res[rn][1]:
            hb_by_res[rn] = (f"{rn}:{ra}-{la}({d:.2f}A,{ang:.0f}deg)", d)
    hb_list = [v[0] for v in sorted(hb_by_res.values(), key=lambda x: x[1])]

    hal_by_res = {}
    for rn, ra, la, d in hal_contacts:
        if rn not in hal_by_res or d < hal_by_res[rn][1]:
            hal_by_res[rn] = (f"{rn}:{ra}-{la}({d:.2f}A)", d)
    hal_list = [v[0] for v in sorted(hal_by_res.values(), key=lambda x: x[1])]

    da_by_res = {}
    for rn, rnum, ra, la, d, ang in da_subopt:
        if rn not in hb_by_res and (rn not in da_by_res or d < da_by_res[rn][1]):
            da_by_res[rn] = (f"{rn}:{ra}-{la}({d:.2f}A,{ang:.0f}deg)", d)
    da_list = [v[0] for v in sorted(da_by_res.values(), key=lambda x: x[1])]

    row_info = res_df[res_df["SafeName"] == snm].iloc[0]
    inter_rows.append({
        "Name": row_info["Name"],
        "SafeName": snm,
        "Category": row_info["Category"],
        "Vina_Affinity_kcal": row_info["Vina_Affinity_kcal"],
        "QED": row_info["QED"],
        "N_HBond_Res": len(hb_list),
        "HBonds": "; ".join(hb_list[:6]),
        "N_Halogen_Polar_Contacts": len(hal_list),
        "Halogen_Polar_Contacts": "; ".join(hal_list[:6]),
        "Close_DA_Polar_Suboptimal_Angle": "; ".join(da_list[:6]),
        "N_Hydrophobic_Res": len(hydrophobic),
        "Hydrophobic_Res": "; ".join(sorted(hydrophobic)[:10]),
        "Pore_Contacts": "; ".join(sorted(polar_pore)),
        "N_Pore_Contacts": len(polar_pore),
    })
    print(f"  {row_info['Name']:25s} ({row_info['Vina_Affinity_kcal']:6.2f}): HBond={len(hb_list)}, Hal/PolarF={len(hal_list)}, HP={len(hydrophobic)}, Pore={sorted(polar_pore)}")

inter_df = pd.DataFrame(inter_rows)
inter_df.to_csv(os.path.join(DOCK_DIR, "slc39a8_3d_interactions.csv"), index=False)

# === Render Figure 10: SLC39A8 Virtual Screening & 3D Interaction Profile ===
fig = plt.figure(figsize=(16, 11.5))
gs = fig.add_gridspec(2, 2, hspace=0.38, wspace=0.32)

# Panel A: Top 20 Compounds Waterfall
ax1 = fig.add_subplot(gs[0, 0])
top20 = res_df.head(20).iloc[::-1]
cat_cols = []
for c in top20["Category"]:
    if "OA" in c: cat_cols.append("#ff7f0e")
    elif "RA" in c: cat_cols.append("#d62728")
    elif "Chelator" in c or "Zn" in c or "Tetracycline" in c: cat_cols.append("#9467bd")
    elif "S100A9" in c or "TLR4" in c: cat_cols.append("#1f77b4")
    else: cat_cols.append("#2ca02c")
ax1.barh(top20["Name"], -top20["Vina_Affinity_kcal"], color=cat_cols, edgecolor="k", linewidth=0.4)
ax1.set_xlabel("-AutoDock Vina Affinity (kcal/mol)")
ax1.set_title("A. Top 20 Hits Screening Against SLC39A8 Pore (n=42)", fontweight="bold")
ax1.tick_params(axis="y", labelsize=8)
ax1.grid(axis="x", alpha=0.25)

# Custom legend for Panel A
from matplotlib.patches import Patch
legend_elems = [
    Patch(facecolor="#d62728", edgecolor="k", label="RA DMARD/NSAID"),
    Patch(facecolor="#ff7f0e", edgecolor="k", label="OA Drug"),
    Patch(facecolor="#9467bd", edgecolor="k", label="Metal Chelator"),
    Patch(facecolor="#1f77b4", edgecolor="k", label="S100A9/TLR4 Modulator"),
    Patch(facecolor="#2ca02c", edgecolor="k", label="Natural Product"),
]
ax1.legend(handles=legend_elems, fontsize=7, loc="lower right")

# Panel B: Binding Affinity vs QED Drug-Likeness
ax2 = fig.add_subplot(gs[0, 1])
sc = ax2.scatter(res_df["QED"], -res_df["Vina_Affinity_kcal"], c=res_df["Ligand_Efficiency"],
                 cmap="viridis", s=65, edgecolors="k", linewidths=0.5)
plt.colorbar(sc, ax=ax2, label="Ligand Efficiency (kcal/mol/HA)")
for _, r in res_df.head(11).iterrows():
    ax2.text(r["QED"] + 0.012, -r["Vina_Affinity_kcal"] + 0.04, r["Name"], fontsize=7.5)
ax2.axhline(7.1, ls="--", color="gray", lw=0.9)
ax2.axvline(0.5, ls="--", color="gray", lw=0.9)
ax2.set_xlabel("QED Drug-Likeness Score")
ax2.set_ylabel("-AutoDock Vina Affinity (kcal/mol)")
ax2.set_title("B. Affinity vs Drug-Likeness & Optimal Repurposing Quadrant", fontweight="bold")
ax2.grid(alpha=0.25)

# Panel C: Residue-Level Contact Map across Top Ligands & Canonical ZIP8 Pore
ax3 = fig.add_subplot(gs[1, 0])
key_res_order = ["CYS310", "ASP311", "HIS314", "ASN315", "ASP318", "GLU343", "GLU344", "HIS347", "GLU348", "ASP351", "ASN369", "ASP410", "GLU414"]
mat = pd.DataFrame(0, index=inter_df["Name"].head(12), columns=key_res_order)
for _, r in inter_df.head(12).iterrows():
    hb_s = str(r["HBonds"])
    hp_s = str(r["Hydrophobic_Res"])
    pc_s = str(r["Pore_Contacts"])
    for res_nm in key_res_order:
        if res_nm in hb_s:
            mat.loc[r["Name"], res_nm] = 2
        elif res_nm in hp_s or res_nm in pc_s:
            mat.loc[r["Name"], res_nm] = 1
sns.heatmap(mat, cmap=["#f7f7f7", "#6baed6", "#d62728"], vmin=0, vmax=2,
            cbar_kws={"ticks": [0, 1, 2], "label": "0=None, 1=Close/Hydrophobic, 2=H-Bond"}, linewidths=0.5, ax=ax3)
ax3.set_title("C. Direct Contacts at Canonical ZIP8 EEXPHEXGD Pore", fontweight="bold")
ax3.tick_params(axis="x", rotation=35, labelsize=8)
ax3.tick_params(axis="y", labelsize=8)

# Panel D: 3D Pore & Top Clinical Candidates Overlay
ax4 = fig.add_subplot(gs[1, 1], projection="3d")
pore_ids = [314, 318, 343, 344, 347, 348, 351, 369, 410]
pore_pts = np.array([ch[i]["CA"].get_coord() for i in pore_ids])
ax4.scatter(pore_pts[:, 0], pore_pts[:, 1], pore_pts[:, 2], c="#1f77b4", s=95, label="ZIP8 Metal Pore CA")
for i_r, pt in zip(pore_ids, pore_pts):
    ax4.text(pt[0], pt[1], pt[2] + 0.7, f"{ch[i_r].get_resname()}{i_r}", fontsize=6.8)

for snm, lbl, col in [
    (res_df.iloc[0]["SafeName"], f"{res_df.iloc[0]['Name']} ({res_df.iloc[0]['Vina_Affinity_kcal']:.2f})", "#d62728"),
    ("Meloxicam", "Meloxicam (-7.55)", "#ff7f0e"),
    ("Deferasirox", "Deferasirox (-7.59)", "#9467bd"),
]:
    lpdb = os.path.join(PLIP_DIR, f"{snm}_mode1.pdb")
    if os.path.exists(lpdb):
        xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(lpdb) if l.startswith(("ATOM", "HETATM"))])
        ax4.scatter(xyz[:, 0], xyz[:, 1], xyz[:, 2], c=col, s=22, alpha=0.85, label=lbl)

ax4.set_xlabel("X (A)")
ax4.set_ylabel("Y (A)")
ax4.set_zlabel("Z (A)")
ax4.set_title("D. 3D Pore Occlusion by Top Clinical Repurposing Hits", fontweight="bold")
ax4.legend(fontsize=7, loc="best")

plt.savefig(os.path.join(FIG_DIR, "fig10_slc39a8_virtual_screening.png"), dpi=220, bbox_inches="tight")
plt.close()
print("\nSaved fig10_slc39a8_virtual_screening.png successfully.")
