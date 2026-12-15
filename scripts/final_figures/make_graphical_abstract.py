# -*- coding: utf-8 -*-
"""Surgical high-resolution enhancement of the user-selected Graphical Abstract.

Starting from the lossless 1344x756 submission_package/02_Figures/GraphicalAbstract.png:
  1. Upscales cleanly 2x (2688x1512) at 300 dpi for crisp print/online rendering.
  2. Hue-selective harmonic diffusion inpainting removes the distorted neon-green
     4-fused-ring cartoon inside the SLC39A8 pore while preserving underlying helices.
  3. Embeds the genuine RDKit-rendered Tasquinimod chemical structure inside a frosted
     pocket lens in the SLC39A8 vestibule with a single clean pointer line.
  4. Replaces the aggressive red 'X' on the Zn2+ influx arrow with a steric T-bar
     and a conservative 'Dynamic gate' label (the manuscript refutes static occlusion).
  5. Uses selective text-stroke inpainting inside the nucleus (preserving the radial
     gradient, blue arrows, and collagen fibers) and clean vector-crisp redraws for
     the bottom evidence cards at native 2x resolution.
"""
import os
import sys
import io
import numpy as np
import pandas as pd
from scipy.ndimage import binary_dilation
from PIL import Image, ImageDraw, ImageFont, ImageFilter
from rdkit import Chem
from rdkit.Chem import Draw, rdDepictor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nature_style as ns

P = ns.get_paths()


def _load_font(size, bold=False):
    candidates = (
        ["C:/Windows/Fonts/arialbd.ttf", "C:/Windows/Fonts/calibrib.ttf"]
        if bold
        else ["C:/Windows/Fonts/arial.ttf", "C:/Windows/Fonts/calibri.ttf"]
    )
    for fp in candidates:
        if os.path.exists(fp):
            return ImageFont.truetype(fp, size=size)
    return ImageFont.load_default()


def _inpaint_harmonic(arr_rgb, mask, n_iter=500):
    """Smooth harmonic/Laplace diffusion inpainting over boolean mask (H, W)."""
    out = arr_rgb.astype(np.float32).copy()
    ys, xs = np.where(mask)
    if len(ys) == 0:
        return arr_rgb
    y0, y1 = max(ys.min() - 2, 1), min(ys.max() + 3, out.shape[0] - 1)
    x0, x1 = max(xs.min() - 2, 1), min(xs.max() + 3, out.shape[1] - 1)

    sub = out[y0:y1, x0:x1]
    sub_m = mask[y0:y1, x0:x1]

    for ry in range(sub.shape[0]):
        row_m = sub_m[ry]
        if not np.any(row_m):
            continue
        valid_x = np.where(~row_m)[0]
        if len(valid_x) >= 2:
            mx = np.where(row_m)[0]
            for ch in range(3):
                sub[ry, mx, ch] = np.interp(mx, valid_x, sub[ry, valid_x, ch])

    for _ in range(n_iter):
        avg = 0.25 * (
            sub[:-2, 1:-1] + sub[2:, 1:-1] + sub[1:-1, :-2] + sub[1:-1, 2:]
        )
        m_inner = sub_m[1:-1, 1:-1]
        sub[1:-1, 1:-1][m_inner] = avg[m_inner]

    out[y0:y1, x0:x1] = np.where(sub_m[..., None], sub, out[y0:y1, x0:x1])
    return np.clip(out, 0, 255).astype(np.uint8)


def _erase_dark_text_box(arr_rgb, x0, y0, x1, y1, bg_diff_thresh=14, dilate=2):
    """Erase only text strokes darker than surrounding local pale background."""
    sub = arr_rgb[y0:y1, x0:x1].astype(np.float32)
    lum = 0.299 * sub[:, :, 0] + 0.587 * sub[:, :, 1] + 0.114 * sub[:, :, 2]
    # Estimate smooth local background from 85th percentile of each row/col margin
    bg_lum = np.percentile(lum, 85)
    tmask = (bg_lum - lum) > bg_diff_thresh
    tmask = binary_dilation(tmask, iterations=dilate)
    full_mask = np.zeros(arr_rgb.shape[:2], dtype=bool)
    full_mask[y0:y1, x0:x1] = tmask
    return _inpaint_harmonic(arr_rgb, full_mask, n_iter=380)


def _render_tasquinimod_rdkit(smiles, w=360, h=460):
    """Render genuine Tasquinimod structure rotated vertically for pore vestibule display."""
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)
    conf = mol.GetConformer()
    pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(mol.GetNumAtoms())])
    pts_c = pts - pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts_c)
    principal = vt[0]
    cur_ang = np.arctan2(principal[1], principal[0])
    target_ang = np.deg2rad(78.0)
    theta = target_ang - cur_ang
    R = np.array([[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]])
    rot = pts_c @ R.T
    for i in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(i, (float(rot[i, 0]), float(rot[i, 1]), 0.0))

    drawer = Draw.MolDraw2DCairo(w, h)
    opts = drawer.drawOptions()
    opts.clearBackground = False
    opts.bondLineWidth = 3.2
    opts.minFontSize = 22
    opts.padding = 0.08
    opts.setAtomPalette({
        6: (0.04, 0.36, 0.24),
        7: (0.09, 0.28, 0.68),
        8: (0.78, 0.14, 0.14),
        9: (0.04, 0.52, 0.56),
        0: (0.04, 0.36, 0.24),
    })
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGBA")


def make_graphical_abstract():
    # Use the frozen base art: the package copy is this script's own output, so reading it
    # back would upscale an already-enhanced image.
    frozen = os.path.join(P["OUT_ASSET"], "GraphicalAbstract_base_1344x756.png")
    src_path = frozen if os.path.exists(frozen) else os.path.join(
        P["STUDY_ROOT"], "submission_package", "02_Figures", "GraphicalAbstract.png")
    lib = pd.read_csv(os.path.join(P["RES"], "docking", "ligand_library.csv")).set_index("Name")
    tasq_smiles = str(lib.loc["Tasquinimod", "SMILES"])

    base = Image.open(src_path).convert("RGB")
    arr = np.array(base)
    # Remove the original overclaiming title and the untested TLR4 'Blockade' label;
    # both are redrawn below with hypothesis-consistent wording.
    arr = _erase_dark_text_box(arr, 38, 28, 1306, 88, bg_diff_thresh=12, dilate=2)
    arr = _erase_dark_text_box(arr, 1170, 246, 1330, 305, bg_diff_thresh=12, dilate=2)

    # 1. Remove fake neon-green 4-fused-ring cartoon inside pore (x: 1076..1152, y: 368..480)
    sub = arr[368:480, 1076:1152].astype(np.int16)
    g_excess = sub[:, :, 1] - np.maximum(sub[:, :, 0], sub[:, :, 2])
    green_mask_sub = (g_excess > 6) | (
        (sub[:, :, 1] > 145) & (sub[:, :, 1] - sub[:, :, 2] > 28) & (sub[:, :, 1] >= sub[:, :, 0] - 4)
    )
    green_mask_sub = binary_dilation(green_mask_sub, iterations=3)
    full_green_mask = np.zeros(arr.shape[:2], dtype=bool)
    full_green_mask[368:480, 1076:1152] = green_mask_sub
    arr = _inpaint_harmonic(arr, full_green_mask, n_iter=550)

    # 2. Completely remove red 'X' across full height (x: 1092..1130, y: 292..335) & restore slate arrow shaft
    sub_x = arr[292:335, 1092:1130].astype(np.int16)
    red_mask = (sub_x[:, :, 0] - sub_x[:, :, 1] > 20) & (sub_x[:, :, 0] > 115)
    red_mask = binary_dilation(red_mask, iterations=2)
    full_red_mask = np.zeros(arr.shape[:2], dtype=bool)
    full_red_mask[292:335, 1092:1130] = red_mask
    arr = _inpaint_harmonic(arr, full_red_mask, n_iter=420)
    # Copy exact 10-px anti-aliased arrow shaft profile (white-edge-shaft-edge-white) vertically
    arr[280:338, 1106:1116] = arr[339:340, 1106:1116]

    # 3. Selectively erase only faint grey nucleus text strokes (leaving arrows, radial gradient & collagen intact!)
    arr = _erase_dark_text_box(arr, 498, 545, 652, 574, bg_diff_thresh=10, dilate=2)
    arr = _erase_dark_text_box(arr, 520, 616, 632, 658, bg_diff_thresh=10, dilate=2)

    # 5. Upscale 2x (2688x1512) cleanly with Lanczos + subtle edge sharpening
    S = 2
    im_up = Image.fromarray(arr).resize((base.width * S, base.height * S), Image.Resampling.LANCZOS)
    im_up = im_up.filter(ImageFilter.UnsharpMask(radius=0.8, percent=38, threshold=3))
    im_rgba = im_up.convert("RGBA")
    draw = ImageDraw.Draw(im_rgba)

    title = "NFIC Loss and SLC39A8 (ZIP8) Activation in Inflammatory KOA: Prioritizing Tasquinimod"
    fs = 28 * S
    while draw.textlength(title, font=_load_font(fs, bold=True)) > 1240 * S and fs > 20 * S:
        fs -= S
    draw.text((base.width * S / 2, 58 * S), title, fill=(11, 35, 65, 255),
              font=_load_font(fs, bold=True), anchor="mm")
    f_block = _load_font(13 * S, bold=False)
    draw.text((1250 * S, 258 * S), "S100A9–TLR4", fill=(35, 48, 66, 255), font=f_block, anchor="mm")
    draw.text((1250 * S, 282 * S), "(proposed)", fill=(35, 48, 66, 255), font=f_block, anchor="mm")

    # 6. Redraw crisp high-contrast nucleus labels at native 2x
    f_nuc = _load_font(15 * S, bold=True)
    draw.text((575 * S, 559 * S), "SOX9 / TCF7L1 ↓", fill=(20, 52, 92, 255), font=f_nuc, anchor="mm")
    draw.text((575 * S, 628 * S), "Homeostasis", fill=(20, 52, 92, 255), font=f_nuc, anchor="mm")
    draw.text((575 * S, 646 * S), "Loss", fill=(20, 52, 92, 255), font=f_nuc, anchor="mm")

    # 7. Embed genuine RDKit Tasquinimod inside frosted vestibule pocket lens
    lens_cx, lens_cy = 1114 * S, 424 * S
    lens_rx, lens_ry = 48 * S, 62 * S
    overlay = Image.new("RGBA", im_rgba.size, (0, 0, 0, 0))
    od = ImageDraw.Draw(overlay)
    od.ellipse(
        [lens_cx - lens_rx, lens_cy - lens_ry, lens_cx + lens_rx, lens_cy + lens_ry],
        fill=(252, 254, 251, 228),
        outline=(15, 118, 110, 235),
        width=2 * S,
    )
    im_rgba = Image.alpha_composite(im_rgba, overlay)

    mol_img = _render_tasquinimod_rdkit(tasq_smiles, w=int(lens_rx * 1.95), h=int(lens_ry * 1.90))
    im_rgba.alpha_composite(mol_img, (int(lens_cx - mol_img.width / 2), int(lens_cy - mol_img.height / 2)))

    # The native black pointer line cleanly connects Tasquinimod to the pocket lens rim.
    draw = ImageDraw.Draw(im_rgba)

    # 8. Draw the (dynamic, not permanent) gate T-bar and compact 'Dynamic gate' label
    draw.line([(1097 * S, 306 * S), (1125 * S, 306 * S)], fill=(180, 52, 42, 255), width=3 * S)
    f_pred = _load_font(8.5 * S, bold=True)
    draw.text((1091 * S, 282 * S), "Dynamic gate", fill=(165, 42, 34, 255),
              font=f_pred, anchor="rm")
    draw.line([(1091 * S, 286 * S), (1103 * S, 303 * S)], fill=(180, 52, 42, 210), width=1 * S)

    # 9. Clean smooth vector-white interior + sharp native 2x text for bottom cards
    im_final = im_rgba.convert("RGB")
    d2 = ImageDraw.Draw(im_final)

    # Panel 1 bottom card interior (clean rounded white fill inside border, keeping toggle on left)
    d2.rounded_rectangle([98 * S, 666 * S, 418 * S, 718 * S], radius=6 * S, fill=(247, 249, 252))
    f_p1t = _load_font(14 * S, bold=True)
    f_p1s = _load_font(12 * S, bold=False)
    d2.text((258 * S, 681 * S), "Local Synovial–Cartilage Switch", fill=(17, 24, 39), font=f_p1t, anchor="mm")
    d2.text((258 * S, 703 * S), "(Small Shared Polygenicity: rg = 0.058)", fill=(51, 65, 85), font=f_p1s, anchor="mm")

    # Panel 3 bottom card interior (uniform clean card fill + dynamically spaced bold/regular columns)
    d2.rounded_rectangle([918 * S, 608 * S, 1304 * S, 720 * S], radius=8 * S, fill=(247, 249, 252))
    f_p3h = _load_font(14 * S, bold=True)
    f_p3b = _load_font(12 * S, bold=True)
    f_p3r = _load_font(12 * S, bold=False)
    d2.text((1112 * S, 624 * S), "MD Gate Occupancy vs. MM Energy", fill=(17, 24, 39), font=f_p3h, anchor="mm")

    rows = [
        ("check", 652, "Tasquinimod:", "Highest Occupancy (MD)", (17, 24, 39)),
        ("dash", 677, "Meloxicam:", "Bound; Loses Pore Contact", (51, 65, 85)),
        ("dash", 702, "Deferasirox:", "Best MM Energy; Sits Farthest", (51, 65, 85)),
    ]
    for kind, y_px, b_txt, r_txt, r_col in rows:
        cy = y_px * S
        if kind == "check":
            cx = 942 * S
            d2.line([(cx - 5 * S, cy), (cx - 1 * S, cy + 4 * S), (cx + 6 * S, cy - 5 * S)],
                    fill=(15, 118, 110), width=2 * S)
        else:
            d2.line([(937 * S, cy), (948 * S, cy)], fill=(100, 116, 139), width=2 * S)
        x_start = 958 * S
        d2.text((x_start, cy), b_txt, fill=(17, 24, 39), font=f_p3b, anchor="lm")
        bw = d2.textlength(b_txt, font=f_p3b)
        d2.text((x_start + bw + 6 * S, cy), r_txt, fill=r_col, font=f_p3r, anchor="lm")

    d2.text((672 * S, 742 * S),
            "Schematic model: candidate relationships; functional validation pending.",
            fill=(71, 85, 105), font=_load_font(10 * S, bold=False), anchor="mm")

    os.makedirs(P["OUT_FIG"], exist_ok=True)
    out_png = os.path.join(P["OUT_FIG"], "GraphicalAbstract.png")
    im_final.save(out_png, dpi=(300, 300))
    print(f"[saved] {out_png} ({im_final.size}, 300 dpi)")


if __name__ == "__main__":
    make_graphical_abstract()
