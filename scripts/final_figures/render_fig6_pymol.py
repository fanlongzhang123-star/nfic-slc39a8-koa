# -*- coding: utf-8 -*-
"""Render crisp PyMOL 3D views for upgraded Figure 6 and Graphical Abstract."""
import os
import json
import numpy as np
import pymol
from pymol import cmd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
A_DIR = os.path.dirname(SCRIPT_DIR)
STUDY_ROOT = os.path.dirname(A_DIR)
DOCK_DIR = os.path.join(STUDY_ROOT, "results", "docking")
FRAMES_DIR = os.path.join(STUDY_ROOT, "results", "md", "frames")
ASSETS = os.path.join(A_DIR, "assets")
os.makedirs(ASSETS, exist_ok=True)

pymol.finish_launching(["pymol", "-cq"])


def common_settings(opaque=1):
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", opaque)
    cmd.set("orthoscopic", 1)
    cmd.set("depth_cue", 0)
    cmd.set("ray_shadows", 0)
    cmd.set("antialias", 2)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_side_chain_helper", 1)
    cmd.set("specular", 0.22)
    cmd.set("ambient", 0.35)


def align_vertical_tm(obj):
    """Rotate object(s) so TM helical axis (cyto 410+414 -> extra 314+315) is vertical (+Y)."""
    cyto = np.asarray(cmd.get_coords(f"{obj} and resi 410+414 and name CA")).mean(axis=0)
    extra = np.asarray(cmd.get_coords(f"{obj} and resi 314+315 and name CA")).mean(axis=0)
    v = (extra - cyto) / np.linalg.norm(extra - cyto)
    up = np.array([0.0, 1.0, 0.0])
    r = np.cross(v, up)
    ang = float(np.degrees(np.arccos(np.clip(np.dot(v, up), -1, 1))))
    return ([float(x) for x in r / np.linalg.norm(r)], ang) if np.linalg.norm(r) > 1e-6 else (None, 0.0)


def render_docked_vestibule():
    cmd.reinitialize()
    common_settings(opaque=1)
    cmd.load(os.path.join(DOCK_DIR, "SLC39A8_TM_core.pdb"), "rec")
    cmd.load(os.path.join(DOCK_DIR, "plip", "Tasquinimod_mode1.pdb"), "tasq")
    cmd.load(os.path.join(DOCK_DIR, "plip", "Deferasirox_mode1.pdb"), "defer")

    # Protein cartoon in soft steel blue-grey
    cmd.hide("everything", "rec")
    cmd.show("cartoon", "rec")
    cmd.set_color("helix_ice", [0.80, 0.85, 0.92])
    cmd.color("helix_ice", "rec")
    cmd.set("cartoon_transparency", 0.48, "rec")

    # Pore motif residues
    cmd.select("pore_res", "rec and resi 310+311+314+315+347+351+410+414")
    cmd.show("sticks", "pore_res")
    cmd.set("stick_radius", 0.14, "pore_res")
    cmd.set_color("porecyan", [0.06, 0.68, 0.76])
    cmd.color("porecyan", "pore_res and elem C")
    cmd.color("blue", "pore_res and elem N")
    cmd.color("red", "pore_res and elem O")

    # Local translucent pocket surface ONLY around pore_res to frame the vestibule without washing out helices
    cmd.create("pocket_surf", "rec and byres (rec within 6.5 of (pore_res or tasq))")
    cmd.hide("everything", "pocket_surf")
    cmd.show("surface", "pocket_surf")
    cmd.set_color("cav_blue", [0.74, 0.84, 0.95])
    cmd.color("cav_blue", "pocket_surf")
    cmd.set("transparency", 0.74, "pocket_surf")

    # Ligands: Tasquinimod (deep navy) vs Deferasirox (emerald green)
    cmd.set_color("navy_tasq", [0.11, 0.31, 0.54])
    cmd.set_color("em_def", [0.18, 0.54, 0.41])

    cmd.show_as("sticks", "tasq")
    cmd.set("stick_radius", 0.23, "tasq")
    cmd.color("navy_tasq", "tasq and elem C")
    cmd.color("blue", "tasq and elem N")
    cmd.color("red", "tasq and elem O")
    cmd.color("aquamarine", "tasq and elem F")

    cmd.show_as("sticks", "defer")
    cmd.set("stick_radius", 0.18, "defer")
    cmd.color("em_def", "defer and elem C")
    cmd.color("blue", "defer and elem N")
    cmd.color("red", "defer and elem O")

    # Polar/halogen contacts for Tasquinimod
    cmd.distance("tasq_contacts", "tasq", "rec and (pore_res or resi 402)", cutoff=3.6, mode=2)
    cmd.hide("labels", "tasq_contacts")
    cmd.set("dash_color", "navy_tasq", "tasq_contacts")
    cmd.set("dash_width", 2.6, "tasq_contacts")
    cmd.set("dash_gap", 0.22, "tasq_contacts")

    cmd.center("pore_res")
    cmd.orient("pore_res")
    cmd.turn("x", -20)
    cmd.turn("y", 16)
    cmd.zoom("tasq or defer or pore_res", buffer=5.8)

    W, H = 1600, 1450
    cmd.ray(W, H)
    out_png = os.path.join(ASSETS, "fig6_3d_docked_tasq.png")
    cmd.png(out_png, dpi=300)

    view = cmd.get_view()
    R = np.array(view[0:9]).reshape(3, 3)
    shift = np.array(view[9:12])
    pivot = np.array(view[12:15])
    fov = abs(view[17])
    half_h = -shift[2] * np.tan(np.deg2rad(fov / 2.0))
    half_w = half_h * (W / H)

    def world_to_px(xyz):
        cam = R.T @ (np.asarray(xyz) - pivot) + shift
        nx = cam[0] / half_w
        ny = cam[1] / half_h
        return [float((nx + 1.0) * 0.5 * W), float((1.0 - ny) * 0.5 * H)]

    targets = {
        "Asp351": "rec and resi 351 and name CG",
        "His347": "rec and resi 347 and name CG",
        "Asp311": "rec and resi 311 and name CG",
        "His314": "rec and resi 314 and name CG",
        "Asn315": "rec and resi 315 and name CG",
        "Asp410": "rec and resi 410 and name CG",
        "Glu414": "rec and resi 414 and name CD",
        "Tasquinimod": "tasq",
        "Deferasirox": "defer",
    }
    coords = {"width": W, "height": H, "points": {}}
    for k, sel in targets.items():
        c = cmd.get_coords(sel)
        if c is not None and len(c) > 0:
            coords["points"][k] = world_to_px(c.mean(axis=0))

    with open(os.path.join(ASSETS, "fig6_3d_coords.json"), "w", encoding="utf-8") as f:
        json.dump(coords, f, indent=2)
    print("Saved docked 3D render:", out_png)


def render_md_endstates():
    cmd.reinitialize()
    common_settings(opaque=1)
    cmd.set("stick_radius", 0.16)

    cmd.set_color("navy_tasq", [0.11, 0.31, 0.54])
    cmd.set_color("amber_mel", [0.85, 0.42, 0.15])
    cmd.set_color("em_def", [0.18, 0.54, 0.41])
    cmd.set_color("porecyan", [0.06, 0.68, 0.76])
    cmd.set_color("gatewheat", [0.88, 0.67, 0.30])
    cmd.set_color("helix_ice", [0.78, 0.84, 0.91])

    systems = [
        ("TasquinimodFL_t20", "navy_tasq", "fig6_md_tasq_t20.png"),
        ("MeloxicamFL_t20", "amber_mel", "fig6_md_melox_t20.png"),
        ("DeferasiroxFL_t20", "em_def", "fig6_md_defer_t20.png"),
    ]
    ref = "TasquinimodFL_t20"
    for name, lcol, _ in systems:
        cmd.load(os.path.join(FRAMES_DIR, name + ".pdb"), name)
        cmd.hide("everything", name)
        cmd.show("cartoon", name)
        cmd.color("helix_ice", name)
        cmd.color("gatewheat", f"{name} and resi 224-296")
        cmd.set("cartoon_transparency", 0.38, name)
        pore = f"{name} and resi 310+311+314+347+351+410+414"
        cmd.show("sticks", pore)
        cmd.color("porecyan", f"{pore} and elem C")
        cmd.color("blue", f"{pore} and elem N")
        cmd.color("red", f"{pore} and elem O")
        lig = f"{name} and resname LIG"
        cmd.show("spheres", lig)
        cmd.set("sphere_scale", 0.44, lig)
        cmd.color(lcol, f"{lig} and elem C")
        cmd.color("blue", f"{lig} and elem N")
        cmd.color("red", f"{lig} and elem O")
        cmd.color("aquamarine", f"{lig} and elem F")
        cmd.color("yellow", f"{lig} and elem S")

    for name, _, _ in systems:
        if name != ref:
            cmd.align(f"{name} and polymer and name CA", f"{ref} and polymer and name CA", cycles=0)

    # Rotate so pore axis is strictly vertical (+Y) using TM core CA atoms
    cyto = np.asarray(cmd.get_coords(f"{ref} and resi 410+414")).mean(axis=0)
    extra = np.asarray(cmd.get_coords(f"{ref} and resi 314+315")).mean(axis=0)
    v = (extra - cyto) / np.linalg.norm(extra - cyto)
    up = np.array([0.0, 1.0, 0.0])
    r = np.cross(v, up)
    ang = float(np.degrees(np.arccos(np.clip(np.dot(v, up), -1, 1))))
    if np.linalg.norm(r) > 1e-6:
        ax = [float(x) for x in r / np.linalg.norm(r)]
        for name, _, _ in systems:
            cmd.rotate(ax, ang, name)

    cmd.disable("all")
    cmd.enable(ref)
    cmd.reset()
    # Keep upright camera without tilting off Y axis
    cmd.zoom(f"({ref} and resi 310+314+347+410) or ({ref} and resname LIG)", buffer=11.5)
    ref_view = cmd.get_view()

    for name, _, fname in systems:
        cmd.disable("all")
        cmd.enable(name)
        cmd.set_view(ref_view)
        cmd.deselect()
        out = os.path.join(ASSETS, fname)
        cmd.ray(900, 720)
        cmd.png(out, dpi=300)
        print("Saved MD snapshot:", out)

    # Render clean upright TM+IDR+Tasquinimod with transparent background for Graphical Abstract
    cmd.reinitialize()
    common_settings(opaque=0)
    cmd.load(os.path.join(FRAMES_DIR, "TasquinimodFL_t20.pdb"), "ga")
    cmd.hide("everything", "ga")
    cmd.show("cartoon", "ga and resi 126-460")
    cmd.set_color("tm_copper", [0.82, 0.56, 0.34])
    cmd.set_color("gatewheat", [0.90, 0.72, 0.34])
    cmd.set_color("porecyan", [0.06, 0.72, 0.80])
    cmd.set_color("navy_tasq", [0.11, 0.31, 0.54])
    cmd.color("tm_copper", "ga and resi 126-460")
    cmd.color("gatewheat", "ga and resi 224-296")
    cmd.set("cartoon_transparency", 0.25, "ga")
    pore = "ga and resi 310+311+314+347+351+410+414"
    cmd.show("sticks", pore)
    cmd.color("porecyan", f"{pore} and elem C")
    lig = "ga and resname LIG"
    cmd.show("spheres", lig)
    cmd.set("sphere_scale", 0.48, lig)
    cmd.color("navy_tasq", f"{lig} and elem C")
    cmd.color("blue", f"{lig} and elem N")
    cmd.color("red", f"{lig} and elem O")
    cmd.color("aquamarine", f"{lig} and elem F")

    # Align TM core helices vertically using TM4/5/7 axis (310-318, 340-355, 405-425)
    top_tm = np.asarray(cmd.get_coords("ga and resi 305+338+398 and name CA")).mean(axis=0)
    bot_tm = np.asarray(cmd.get_coords("ga and resi 320+355+420 and name CA")).mean(axis=0)
    # Check which end has extracellular 224-296 gate vs 410-414
    gate_c = np.asarray(cmd.get_coords("ga and resi 224-296 and name CA")).mean(axis=0)
    p314 = np.asarray(cmd.get_coords("ga and resi 314 and name CA")).mean(axis=0)
    p414 = np.asarray(cmd.get_coords("ga and resi 414 and name CA")).mean(axis=0)
    v_tm = (gate_c - p314)
    # Actually use axis from deep TM bottom (resi 180+352+418) to top vestibule (resi 145+314+230)
    b_pt = np.asarray(cmd.get_coords("ga and resi 180+355+420 and name CA")).mean(axis=0)
    t_pt = np.asarray(cmd.get_coords("ga and resi 145+311+398 and name CA")).mean(axis=0)
    v = (t_pt - b_pt) / np.linalg.norm(t_pt - b_pt)
    up = np.array([0.0, 1.0, 0.0])
    r = np.cross(v, up)
    ang = float(np.degrees(np.arccos(np.clip(np.dot(v, up), -1, 1))))
    if np.linalg.norm(r) > 1e-6:
        cmd.rotate([float(x) for x in r / np.linalg.norm(r)], ang, "ga")
    cmd.reset()
    cmd.zoom("ga and resi 135-460", buffer=4.0)
    cmd.ray(1100, 1100)
    cmd.png(os.path.join(ASSETS, "ga_zip8_tasq_3d.png"), dpi=300)
    print("Saved GA 3D protein")


if __name__ == "__main__":
    render_docked_vestibule()
    render_md_endstates()
