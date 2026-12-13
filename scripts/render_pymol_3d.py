import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.image as mpimg
import pymol
from pymol import cmd

pymol.finish_launching(["pymol", "-cq"])

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCK_DIR = os.path.join(ROOT, "results", "docking")
REC_PDB = os.path.join(DOCK_DIR, "SLC39A8_TM_core.pdb")
TASQ_PDB = os.path.join(DOCK_DIR, "plip", "Tasquinimod_mode1.pdb")
MELOX_PDB = os.path.join(DOCK_DIR, "plip", "Meloxicam_mode1.pdb")
DEFER_PDB = os.path.join(DOCK_DIR, "plip", "Deferasirox_mode1.pdb")
SULFA_PDB = os.path.join(DOCK_DIR, "plip", "Sulfasalazine_mode1.pdb")
RAW_PNG = os.path.join(DOCK_DIR, "pymol_slc39a8_raw.png")
OUT_PNG = os.path.join(DOCK_DIR, "pymol_slc39a8_pore_docking.png")

cmd.reinitialize()
cmd.load(REC_PDB, "slc39a8")
cmd.load(TASQ_PDB, "tasquinimod")
cmd.load(DEFER_PDB, "deferasirox")
cmd.load(SULFA_PDB, "sulfasalazine")
cmd.load(MELOX_PDB, "meloxicam")

cmd.bg_color("white")
cmd.set("ray_opaque_background", 1)
cmd.set("orthoscopic", 1)
cmd.set("depth_cue", 0)
cmd.set("ray_shadows", 0)
cmd.set("antialias", 2)
cmd.set("cartoon_fancy_helices", 1)
cmd.set("cartoon_transparency", 0.55, "slc39a8")

cmd.show_as("cartoon", "slc39a8")
cmd.color("lightblue", "slc39a8")

# Highlight canonical ZIP8 EEXPHEXGD + TM4/5/7 pore residues
cmd.select("pore_res", "slc39a8 and resi 310+314+315+318+343+344+347+348+351+410+414")
cmd.show("sticks", "pore_res")
cmd.set("stick_radius", 0.14, "pore_res")
cmd.color("cyan", "pore_res and elem C")
cmd.color("blue", "pore_res and elem N")
cmd.color("red", "pore_res and elem O")

# Style top ligands (distinct high-contrast journal colors)
lig_styles = [
    ("tasquinimod", "firebrick"),
    ("deferasirox", "purpleblue"),
    ("sulfasalazine", "forest"),
    ("meloxicam", "orange"),
]
for obj, col in lig_styles:
    cmd.show_as("sticks", obj)
    cmd.set("stick_radius", 0.21, obj)
    cmd.color(col, f"{obj} and elem C")
    cmd.color("blue", f"{obj} and elem N")
    cmd.color("red", f"{obj} and elem O")
    cmd.color("yellow", f"{obj} and elem S")
    cmd.color("aquamarine", f"{obj} and elem F")

# Polar contacts (<3.6 A) between top ligands and canonical pore residues
cmd.distance("polar_hbonds", "(tasquinimod or meloxicam or sulfasalazine or deferasirox)", "pore_res", cutoff=3.6, mode=2)
cmd.hide("labels", "polar_hbonds")
cmd.set("dash_color", "gray30", "polar_hbonds")
cmd.set("dash_width", 2.4, "polar_hbonds")
cmd.set("dash_gap", 0.25, "polar_hbonds")

# Orient camera for an unobstructed view into the pore and ligands
cmd.center("pore_res")
cmd.orient("pore_res")
cmd.turn("x", -22)
cmd.turn("y", 18)
cmd.zoom("tasquinimod or deferasirox or sulfasalazine or meloxicam or pore_res", buffer=5.5)

W, H = 1600, 1300
cmd.ray(W, H)
cmd.png(RAW_PNG, dpi=300)

# Project exact 3D residue sidechain coordinates into PyMOL orthoscopic pixel space
view = cmd.get_view()
R = np.array(view[0:9]).reshape(3, 3)
shift = np.array(view[9:12])
pivot = np.array(view[12:15])
fov = abs(view[17])
half_h = -shift[2] * np.tan(np.deg2rad(fov / 2.0))
half_w = half_h * (W / H)

def world_to_px(xyz):
    # PyMOL get_view() matrix R transforms world->cam via R.T
    cam = R.T @ (np.asarray(xyz) - pivot) + shift
    nx = cam[0] / half_w
    ny = cam[1] / half_h
    px = (nx + 1.0) * 0.5 * W
    py = (1.0 - ny) * 0.5 * H
    return float(px), float(py)

def get_sel_px(sel):
    coords = cmd.get_coords(sel)
    if coords is None or len(coords) == 0:
        return None
    return world_to_px(coords.mean(axis=0))

# Overlay crisp non-overlapping vector annotations in Matplotlib
img = mpimg.imread(RAW_PNG)
fig, ax = plt.subplots(figsize=(8.0, 6.5), dpi=300)
ax.imshow(img)
ax.set_xlim(0, W)
ax.set_ylim(H, 0)
ax.axis("off")

# Key residues and hand-tuned peripheral label placements (verified against projected px)
res_targets = [
    ("slc39a8 and resi 351 and name CG", "Asp351\n(EEXPHEXGD)", (765, 175), "center"),
    ("slc39a8 and resi 347 and name CG", "His347\n(EEXPHEXGD)", (1090, 225), "left"),
    ("slc39a8 and resi 315 and name CG", "Asn315", (1310, 465), "left"),
    ("slc39a8 and resi 314 and name CG", "His314\n(HEXPH gate)", (1310, 815), "left"),
    ("slc39a8 and resi 410 and name CG", "Asp410\n(TM7 gate)", (680, 1085), "center"),
    ("slc39a8 and resi 414 and name CD", "Glu414\n(TM7 gate)", (250, 960), "right"),
]

for sel, label_txt, xytext, ha in res_targets:
    xy = get_sel_px(sel)
    print(f"{label_txt.splitlines()[0]}: projected px = {xy}")
    if xy is not None:
        ax.annotate(
            label_txt,
            xy=xy,
            xytext=xytext,
            ha=ha,
            va="center",
            fontsize=8.5,
            fontweight="bold",
            color="#0F172A",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#0284C7", lw=0.9, alpha=0.94),
            arrowprops=dict(arrowstyle="-|>", color="#0369A1", lw=1.1, shrinkA=2, shrinkB=4),
        )

# Ligand legend strip at the top
legend_handles = [
    mpatches.Patch(color="#B22222", label="Tasquinimod (-7.66 kcal/mol)"),
    mpatches.Patch(color="#5E3C99", label="Deferasirox (-7.59 kcal/mol)"),
    mpatches.Patch(color="#228B22", label="Sulfasalazine (-7.55 kcal/mol)"),
    mpatches.Patch(color="#FF8C00", label="Meloxicam (-7.55 kcal/mol)"),
    mpatches.Patch(color="#00CED1", label="ZIP8 Pore Motif Residues"),
]
ax.legend(
    handles=legend_handles,
    loc="upper center",
    bbox_to_anchor=(0.5, 1.01),
    ncol=3,
    frameon=True,
    facecolor="white",
    edgecolor="#CBD5E1",
    fontsize=7.8,
    handlelength=1.2,
    columnspacing=1.0,
)

plt.tight_layout(pad=0.2)
fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
print("Saved final annotated PyMOL render:", OUT_PNG, os.path.exists(OUT_PNG))
