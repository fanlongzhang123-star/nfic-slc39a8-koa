# -*- coding: utf-8 -*-
"""Render 3 ligands x 3 time-point snapshots with one fixed camera (pore axis vertical).

All objects are built, aligned and rotated *before* rendering: `cmd.rotate` moves the
atomic coordinates, so rotating a reference and then aligning other objects to it
double-rotates them.  Keeping every object in the scene and only toggling visibility
keeps the camera and the coordinate frame identical across all nine panels.
"""
import os
import numpy as np
import pymol
from pymol import cmd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FRAMES = os.path.join(ROOT, "results", "md", "frames")
OUT = os.path.join(ROOT, "figures", "_snapshots")
os.makedirs(OUT, exist_ok=True)

LIG_COLOR = {"TasquinimodFL": "marine", "MeloxicamFL": "firebrick", "DeferasiroxFL": "forest"}
SYSTEMS = ["TasquinimodFL", "MeloxicamFL", "DeferasiroxFL"]
TAGS = ["t00", "t10", "t20"]
REF = "TasquinimodFL_t00"

pymol.finish_launching(["pymol", "-cq"])
cmd.bg_color("white")
cmd.set("ray_opaque_background", 1)
cmd.set("antialias", 2)
cmd.set("ray_shadows", 0)
cmd.set("depth_cue", 0)
cmd.set("orthoscopic", 1)
cmd.set("cartoon_fancy_helices", 1)
cmd.set("cartoon_side_chain_helper", 1)
cmd.set("stick_radius", 0.16)


def build(name, lig_color):
    path = os.path.join(FRAMES, name + ".pdb")
    cmd.load(path, name)
    cmd.hide("everything", name)
    cmd.show("cartoon", name)
    cmd.color("grey80", name)
    cmd.color("wheat", f"{name} and resi 224-296")
    cmd.set("cartoon_transparency", 0.40, name)
    pore = f"{name} and resi 310+311+314+347+351+410+414"
    cmd.show("sticks", pore)
    cmd.color("cyan", f"{pore} and elem C")
    cmd.color("blue", f"{pore} and elem N")
    cmd.color("red", f"{pore} and elem O")
    lig = f"{name} and resname LIG"
    cmd.show("spheres", lig)
    cmd.set("sphere_scale", 0.34, lig)
    cmd.color(lig_color, f"{lig} and elem C")
    cmd.color("blue", f"{lig} and elem N")
    cmd.color("red", f"{lig} and elem O")
    cmd.color("aquamarine", f"{lig} and elem F")
    cmd.color("yellow", f"{lig} and elem S")


names = [REF]
for s in SYSTEMS:
    for t in TAGS:
        n = f"{s}_{t}"
        if n not in names:
            names.append(n)

for n in names:
    build(n, LIG_COLOR[n.rsplit("_", 1)[0]])

# align every frame on the reference backbone (CA only, so the ligand cannot drag it)
for n in names:
    if n != REF:
        cmd.align(f"{n} and polymer and name CA", f"{REF} and polymer and name CA", cycles=0)
print("aligned", flush=True)

# one global rotation that puts the pore axis vertical
cyto = np.asarray(cmd.get_coords(f"{REF} and resi 410+414")).mean(axis=0)
extra = np.asarray(cmd.get_coords(f"{REF} and resi 314+315")).mean(axis=0)
v = (extra - cyto) / np.linalg.norm(extra - cyto)
up = np.array([0.0, 1.0, 0.0])
r = np.cross(v, up)
ang = float(np.degrees(np.arccos(np.clip(np.dot(v, up), -1, 1))))
print("pore axis", np.round(v, 3), "angle", round(ang, 1), flush=True)
if np.linalg.norm(r) > 1e-6:
    axis = [float(x) for x in r / np.linalg.norm(r)]
    for n in names:
        cmd.rotate(axis, ang, n)

cmd.disable("all")
cmd.enable(REF)
cmd.reset()
cmd.zoom(f"({REF} and resname LIG)", buffer=20)
ref_view = cmd.get_view()

for n in names:
    cmd.disable("all")
    cmd.enable(n)
    cmd.set_view(ref_view)
    cmd.deselect()
    out = os.path.join(OUT, n + ".png")
    cmd.ray(820, 820)
    cmd.png(out, dpi=200)
    print("saved", n, flush=True)

print("done", flush=True)
