import os
import re
import subprocess
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser, PDBIO, Select
from rdkit import Chem
from rdkit.Chem import AllChem, QED, Descriptors, Lipinski
from plip.structure.preparation import PDBComplex
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

DOCK_DIR = r"d:\Antigravity-------01\ra_koa_study\results\docking"
LIG_DIR = os.path.join(DOCK_DIR, "ligands")
OUT_DIR = os.path.join(DOCK_DIR, "poses")
PLIP_DIR = os.path.join(DOCK_DIR, "plip")
FIG_DIR = r"d:\Antigravity-------01\ra_koa_study\figures"
os.makedirs(LIG_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(PLIP_DIR, exist_ok=True)

VINA_EXE = os.path.join(DOCK_DIR, "vina_1.2.5_win.exe")
AF_PDB = r"d:\Antigravity-------01\ra_koa_study\results\option_a\SLC39A8_Q9C0K1_AF.pdb"
REC_PDB = os.path.join(DOCK_DIR, "SLC39A8_TM_core.pdb")
REC_PDBQT = os.path.join(DOCK_DIR, "SLC39A8_TM_core.pdbqt")


# 1. Prepare clean SLC39A8 Transmembrane Core PDB (residues 126-223 & 297-460, trimming disordered N-term & intracellular loop)
class TMCoreSelect(Select):
    def accept_residue(self, residue):
        resseq = residue.id[1]
        return (126 <= resseq <= 223) or (297 <= resseq <= 460)


print("=== 1. Preparing SLC39A8 Transmembrane Pore Receptor ===", flush=True)
parser = PDBParser(QUIET=True)
struct = parser.get_structure("SLC39A8", AF_PDB)
io = PDBIO()
io.set_structure(struct)
io.save(REC_PDB, TMCoreSelect())

# Convert receptor to PDBQT via OpenBabel (add polar hydrogens, Gasteiger charges, rigid -xr)
subprocess.run(["obabel", REC_PDB, "-O", REC_PDBQT, "-xr", "-p", "7.4"], check=True, capture_output=True)
print(f"  Receptor PDBQT ready: {REC_PDBQT} ({os.path.getsize(REC_PDBQT)} bytes)", flush=True)

# Pore center from conserved binuclear metal-binding residues (H314, D318, E343, E344, H347, E348, D351, N369)
ch = list(struct[0].get_chains())[0]
pore_res = [314, 318, 343, 344, 347, 348, 351, 369]
ctr = np.array([ch[i]["CA"].get_coord() for i in pore_res]).mean(axis=0)
print(f"  Grid Box Center: ({ctr[0]:.2f}, {ctr[1]:.2f}, {ctr[2]:.2f}), Size: (24, 24, 26) A", flush=True)

# 2. Prepare 3D ligands + RDKit ADMET/QED + run AutoDock Vina v1.2.5
lig_df = pd.read_csv(os.path.join(DOCK_DIR, "ligand_library.csv"))
results = []

print(f"\n=== 2. Running AutoDock Vina v1.2.5 Docking on {len(lig_df)} Ligands ===", flush=True)
for idx, row in lig_df.iterrows():
    name = row["Name"]
    safe_name = re.sub(r"[^A-Za-z0-9_]+", "_", name).strip("_")
    smi = row["SMILES"]
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        print(f"  SKIP {name} (invalid SMILES)", flush=True)
        continue

    # RDKit drug-likeness & QED
    qed_val = QED.qed(mol)
    mw = Descriptors.MolWt(mol)
    logp = Descriptors.MolLogP(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    n_heavy = mol.GetNumHeavyAtoms()
    ro5_viol = int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)

    # 3D embed + MMFF94 minimization
    mol_h = Chem.AddHs(mol)
    code = AllChem.EmbedMolecule(mol_h, AllChem.ETKDGv3())
    if code != 0:
        code = AllChem.EmbedMolecule(mol_h, useRandomCoords=True)
    try:
        AllChem.MMFFOptimizeMolecule(mol_h, maxIters=500)
    except Exception:
        AllChem.UFFOptimizeMolecule(mol_h, maxIters=500)

    sdf_p = os.path.join(LIG_DIR, f"{safe_name}.sdf")
    pdbqt_p = os.path.join(LIG_DIR, f"{safe_name}.pdbqt")
    out_pdbqt = os.path.join(OUT_DIR, f"{safe_name}_out.pdbqt")

    w = Chem.SDWriter(sdf_p)
    w.write(mol_h)
    w.close()

    subprocess.run(["obabel", sdf_p, "-O", pdbqt_p, "-p", "7.4"], check=True, capture_output=True)

    # Run Vina
    cmd = [
        VINA_EXE,
        "--receptor", REC_PDBQT,
        "--ligand", pdbqt_p,
        "--center_x", f"{ctr[0]:.3f}",
        "--center_y", f"{ctr[1]:.3f}",
        "--center_z", f"{ctr[2]:.3f}",
        "--size_x", "24",
        "--size_y", "24",
        "--size_z", "26",
        "--exhaustiveness", "12",
        "--num_modes", "9",
        "--cpu", "4",
        "--seed", "42",
        "--out", out_pdbqt,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        print(f"  ERR Vina {name}: {proc.stderr[:200]}", flush=True)
        continue

    # Parse top binding affinity from Vina output
    best_aff = np.nan
    for line in proc.stdout.splitlines():
        m = re.match(r"^\s*1\s+(-?\d+\.\d+)\s+", line)
        if m:
            best_aff = float(m.group(1))
            break
    le = -best_aff / max(n_heavy, 1) if pd.notna(best_aff) else np.nan
    results.append({
        "Name": name, "SafeName": safe_name, "Category": row["Category"], "CID": row["CID"],
        "MW": mw, "LogP": logp, "HBD": hbd, "HBA": hba, "TPSA": row["TPSA"],
        "HeavyAtoms": n_heavy, "QED": qed_val, "Lipinski_Viol": ro5_viol,
        "Vina_Affinity_kcal": best_aff, "Ligand_Efficiency": le,
    })
    print(f"  [{idx+1:2d}/{len(lig_df)}] {name:26s} | Vina = {best_aff:6.2f} kcal/mol | LE = {le:.3f} | QED = {qed_val:.2f}", flush=True)

res_df = pd.DataFrame(results).sort_values("Vina_Affinity_kcal")
res_df.to_csv(os.path.join(DOCK_DIR, "slc39a8_vina_screening_results.csv"), index=False)

# === 3. PLIP 3D Interaction Profiling on Top 10 + Key Reference Ligands ===
print("\n=== 3. Running PLIP 3D Protein-Ligand Interaction Profiling on Top Hits ===", flush=True)
top_names = res_df.head(10)["SafeName"].tolist()
for ref_nm in ["Doxycycline", "TPEN", "D_penicillamine"]:
    if ref_nm not in top_names and ref_nm in res_df["SafeName"].values:
        top_names.append(ref_nm)

rec_lines = [l for l in open(REC_PDB, "r").readlines() if l.startswith("ATOM")]
plip_rows = []

for snm in top_names:
    out_pq = os.path.join(OUT_DIR, f"{snm}_out.pdbqt")
    lig_pdb = os.path.join(PLIP_DIR, f"{snm}_mode1.pdb")
    comp_pdb = os.path.join(PLIP_DIR, f"{snm}_complex.pdb")

    # Convert mode 1 from out_pdbqt to PDB
    subprocess.run(["obabel", out_pq, "-O", lig_pdb, "-f", "1", "-l", "1"], check=True, capture_output=True)
    lig_lines = []
    for l in open(lig_pdb, "r"):
        if l.startswith(("ATOM", "HETATM")):
            # Standardize ligand residue as HETATM LIG Z 999
            lig_lines.append("HETATM" + l[6:17] + "LIG Z 999" + l[26:])
    with open(comp_pdb, "w") as f:
        f.writelines(rec_lines)
        f.write("TER\n")
        f.writelines(lig_lines)
        f.write("END\n")

    mol_plip = PDBComplex()
    mol_plip.load_pdb(comp_pdb)
    mol_plip.analyze()
    hb_res, hp_res, pi_res, sb_res = [], [], [], []
    pore_contacts = set()
    pore_set = {310, 311, 314, 315, 318, 342, 343, 344, 347, 348, 351, 369, 410, 414}
    for bsid, inter in mol_plip.interaction_sets.items():
        for hb in inter.hbonds_pdon + inter.hbonds_ldon:
            lbl = f"{hb.restype}{hb.resnr}({hb.distance_ad:.2f}A)"
            hb_res.append(lbl)
            if hb.resnr in pore_set:
                pore_contacts.add(f"{hb.restype}{hb.resnr}")
        for hp in inter.hydrophobic_contacts:
            hp_res.append(f"{hp.restype}{hp.resnr}")
            if hp.resnr in pore_set:
                pore_contacts.add(f"{hp.restype}{hp.resnr}")
        for pi in inter.pistacking:
            pi_res.append(f"{pi.restype}{pi.resnr}")
            if pi.resnr in pore_set:
                pore_contacts.add(f"{pi.restype}{pi.resnr}")
        for sb in inter.saltbridge_lneg + inter.saltbridge_pneg:
            sb_res.append(f"{sb.restype}{sb.resnr}")
            if sb.resnr in pore_set:
                pore_contacts.add(f"{sb.restype}{sb.resnr}")

    aff_val = res_df.loc[res_df["SafeName"] == snm, "Vina_Affinity_kcal"].values[0]
    plip_rows.append({
        "SafeName": snm,
        "Vina_Affinity_kcal": aff_val,
        "N_HBonds": len(hb_res),
        "HBonds": "; ".join(hb_res[:6]),
        "N_Hydrophobic": len(hp_res),
        "Hydrophobic_Res": "; ".join(sorted(set(hp_res))[:8]),
        "N_PiStacking": len(pi_res),
        "PiStacking_Res": "; ".join(sorted(set(pi_res))),
        "N_SaltBridges": len(sb_res),
        "Direct_Pore_Contacts": "; ".join(sorted(pore_contacts)),
    })
    print(f"  PLIP {snm:22s}: HB={len(hb_res)}, HP={len(hp_res)}, Pi={len(pi_res)}, PoreHits={sorted(pore_contacts)}", flush=True)

plip_df = pd.DataFrame(plip_rows)
plip_df.to_csv(os.path.join(DOCK_DIR, "slc39a8_plip_interactions.csv"), index=False)

# === 4. Render Virtual Screening Summary & Structural Binding Figure ===
fig = plt.figure(figsize=(16, 11))
gs = fig.add_gridspec(2, 2, hspace=0.38, wspace=0.3)

# Panel A: Top 20 Virtual Screening Waterfall Barplot
ax1 = fig.add_subplot(gs[0, 0])
top20 = res_df.head(20).iloc[::-1]
cat_cols = []
for c in top20["Category"]:
    if "OA" in c: cat_cols.append("#ff7f0e")
    elif "RA" in c: cat_cols.append("#d62728")
    elif "Chelator" in c or "Zn" in c: cat_cols.append("#9467bd")
    else: cat_cols.append("#2ca02c")
ax1.barh(top20["Name"], -top20["Vina_Affinity_kcal"], color=cat_cols, edgecolor="k", linewidth=0.4)
ax1.set_xlabel("-AutoDock Vina Binding Affinity (kcal/mol)")
ax1.set_title("A. Top 20 Small Molecules Binding SLC39A8 Transmembrane Pore", fontweight="bold")
ax1.tick_params(axis="y", labelsize=8)
ax1.grid(axis="x", alpha=0.25)

# Panel B: Binding Affinity vs QED Drug-Likeness Quadrant
ax2 = fig.add_subplot(gs[0, 1])
sc = ax2.scatter(res_df["QED"], -res_df["Vina_Affinity_kcal"], c=res_df["Ligand_Efficiency"],
                 cmap="viridis", s=65, edgecolors="k", linewidths=0.5)
plt.colorbar(sc, ax=ax2, label="Ligand Efficiency (kcal/mol/HA)")
for _, r in res_df.head(10).iterrows():
    ax2.text(r["QED"] + 0.012, -r["Vina_Affinity_kcal"] + 0.05, r["Name"], fontsize=7.5)
ax2.axhline(7.5, ls="--", color="gray", lw=0.9)
ax2.axvline(0.5, ls="--", color="gray", lw=0.9)
ax2.set_xlabel("QED Quantitative Estimate of Drug-Likeness")
ax2.set_ylabel("-Vina Affinity (kcal/mol)")
ax2.set_title("B. Binding Affinity vs Drug-Likeness & Ligand Efficiency", fontweight="bold")
ax2.grid(alpha=0.25)

# Panel C: PLIP Interaction Matrix across Top Docked Ligands & Pore Residues
ax3 = fig.add_subplot(gs[1, 0])
key_res_order = ["ASP311", "HIS314", "ASN315", "ASP318", "GLU343", "GLU344", "HIS347", "GLU348", "ASP351", "ASN369", "ASP410", "GLU414"]
mat = pd.DataFrame(0, index=plip_df["SafeName"].head(10), columns=key_res_order)
for _, r in plip_df.head(10).iterrows():
    txt = str(r["HBonds"]) + " " + str(r["Hydrophobic_Res"]) + " " + str(r["PiStacking_Res"])
    for res_nm in key_res_order:
        if res_nm in txt:
            if res_nm in str(r["HBonds"]):
                mat.loc[r["SafeName"], res_nm] = 2  # H-bond
            elif res_nm in str(r["PiStacking_Res"]):
                mat.loc[r["SafeName"], res_nm] = 3  # Pi-stacking
            else:
                mat.loc[r["SafeName"], res_nm] = 1  # Hydrophobic
sns.heatmap(mat, cmap=["#f7f7f7", "#6baed6", "#e6550d", "#756bb1"], vmin=0, vmax=3,
            cbar_kws={"ticks": [0, 1, 2, 3], "label": "0=None, 1=Hydrophob, 2=HBond, 3=Pi"}, linewidths=0.5, ax=ax3)
ax3.set_title("C. PLIP Contacts at Canonical ZIP8 EEXPHEXGD Pore Residues", fontweight="bold")
ax3.tick_params(axis="x", rotation=35, labelsize=8)
ax3.tick_params(axis="y", labelsize=8)

# Panel D: 3D Pore & Top Ligand Pose Projection (TM4/5/6 + Top #1 Ligand)
ax4 = fig.add_subplot(gs[1, 1], projection="3d")
pore_pts = np.array([ch[i]["CA"].get_coord() for i in [314, 318, 343, 344, 347, 348, 351, 369, 410]])
ax4.scatter(pore_pts[:, 0], pore_pts[:, 1], pore_pts[:, 2], c="#1f77b4", s=90, label="ZIP8 Pore (H314/E343/H347/E348/D351)")
for i_r, pt in zip([314, 318, 343, 344, 347, 348, 351, 369, 410], pore_pts):
    ax4.text(pt[0], pt[1], pt[2] + 0.8, f"{ch[i_r].get_resname()}{i_r}", fontsize=7)

top1_name = res_df.iloc[0]["SafeName"]
top1_pdb = os.path.join(PLIP_DIR, f"{top1_name}_mode1.pdb")
lig_xyz = []
for l in open(top1_pdb):
    if l.startswith(("ATOM", "HETATM")):
        lig_xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
lig_xyz = np.array(lig_xyz)
ax4.scatter(lig_xyz[:, 0], lig_xyz[:, 1], lig_xyz[:, 2], c="#d62728", s=35, alpha=0.9, label=f"Top Hit: {res_df.iloc[0]['Name']} ({res_df.iloc[0]['Vina_Affinity_kcal']:.2f})")
ax4.set_xlabel("X (A)")
ax4.set_ylabel("Y (A)")
ax4.set_zlabel("Z (A)")
ax4.set_title(f"D. 3D Pore Occlusion by Top Hit ({res_df.iloc[0]['Name']})", fontweight="bold")
ax4.legend(fontsize=7.5, loc="best")

plt.savefig(os.path.join(FIG_DIR, "fig10_slc39a8_virtual_screening.png"), dpi=200, bbox_inches="tight")
plt.close()
print("\nSaved fig10_slc39a8_virtual_screening.png successfully.")
