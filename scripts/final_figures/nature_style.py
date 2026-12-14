# -*- coding: utf-8 -*-
"""Shared publication styling and helpers for upgraded RA/KOA figures (JTM / Nature style).

Outputs are saved at 180 mm double-column print width (600 dpi RGB LZW TIF for main figures,
high-DPI PNG previews, and 600 dpi PNGs for supplementary figures / graphical abstract).
"""
import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyBboxPatch

MM = 1.0 / 25.4
PANEL_W = 180.0 * MM  # standard double-column width in inches

# Unified entity-level color palette shared across EVERY figure and panel
C = dict(
    # Disease continuum
    normal="#7F8894",
    oa="#5A9EC4",
    koa_low="#4A8CC7",
    koa_high="#E0912B",
    arthralgia="#8B7EC8",
    ua="#B96FA2",
    ra_early="#D1524B",
    ra_late="#7E2323",
    ra="#B4322C",
    # Key molecules & arms
    nfic="#0F766E",       # homeostatic TF (deep teal)
    slc39a8="#234B8E",    # catabolic Zn transporter (royal cobalt)
    s100a9="#B83B35",     # myeloid alarmin (crimson)
    mmp="#6B5B95",        # matrix effectors (slate violet)
    sox9="#1F8A5B",       # chondrogenic marker (jade)
    tgfb="#8A6D3B",
    # Drug candidates (strictly unified across Fig 6A, 6B, 6C, 6D and GA)
    tasq="#1D4E89",       # Tasquinimod (deep navy blue)
    melox="#D96B27",      # Meloxicam (warm amber-orange)
    defer="#2D8A68",      # Deferasirox (emerald green)
    sulfa="#7B5EA7",      # Sulfasalazine (violet)
    # Neutrals
    ink="#111827",
    mid="#526071",
    light="#B8C2CC",
    pale="#EEF2F6",
    grid="#E5E9EF",
    accent="#B8860B",
    gold="#C48712",
    white="#FFFFFF",
)


def lig_color(name):
    n = str(name).lower()
    if "tasq" in n:
        return C["tasq"]
    if "melox" in n:
        return C["melox"]
    if "defer" in n:
        return C["defer"]
    if "sulfa" in n:
        return C["sulfa"]
    return C["mid"]


def cat_color(cat):
    c = str(cat)
    if "S100A9" in c:
        return C["tasq"] if False else "#C23B33"
    if "NSAID" in c:
        return "#D97724"
    if "DMARD" in c or "JAKi" in c:
        return "#3B6FB6"
    if "Chelator" in c:
        return "#7B5EA7"
    return "#3B8B68"


def apply_style(base=7.0, small=6.0, tiny=5.3):
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": base,
        "axes.titlesize": base,
        "axes.titleweight": "bold",
        "axes.labelsize": base,
        "axes.labelpad": 2.2,
        "axes.linewidth": 0.6,
        "axes.edgecolor": "#2D3748",
        "axes.labelcolor": C["ink"],
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": small,
        "ytick.labelsize": small,
        "xtick.major.size": 2.5,
        "xtick.major.width": 0.55,
        "ytick.major.size": 2.5,
        "ytick.major.width": 0.55,
        "xtick.color": "#2D3748",
        "ytick.color": "#2D3748",
        "xtick.major.pad": 1.8,
        "ytick.major.pad": 1.8,
        "legend.fontsize": small,
        "legend.frameon": False,
        "legend.handlelength": 1.1,
        "legend.handletextpad": 0.45,
        "legend.labelspacing": 0.28,
        "legend.borderaxespad": 0.3,
        "legend.columnspacing": 0.9,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "savefig.dpi": 600,
        "savefig.bbox": None,
        "savefig.pad_inches": 0.02,
        "mathtext.default": "regular",
        "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "lines.linewidth": 1.0,
        "patch.linewidth": 0.45,
    })
    return base, small, tiny


def hide_axes(ax):
    for s in ("top", "right", "bottom", "left"):
        ax.spines[s].set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])


def soft_grid(ax, axis="y", color=None):
    ax.grid(axis=axis, color=color or C["grid"], lw=0.45, zorder=0)
    ax.set_axisbelow(True)


def panel(ax, letter, title=None, dx=-0.14, dy=1.05, size=8.6, tsize=7.1, tdx=0.068):
    """Draw bold uppercase panel letter and non-overlapping short title above axis."""
    ax.text(dx, dy, letter, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=size, fontweight="bold", color=C["ink"], clip_on=False)
    if title:
        ax.text(dx + tdx, dy - 0.002, title, transform=ax.transAxes,
                ha="left", va="bottom", fontsize=tsize, fontweight="bold",
                color=C["ink"], clip_on=False)


def fig_panel(fig, x, y, letter, title=None, size=8.6, tsize=7.1, dx=0.020):
    """Figure-coordinate panel header for composite/multi-axis blocks."""
    fig.text(x, y, letter, ha="left", va="bottom", fontsize=size,
             fontweight="bold", color=C["ink"])
    if title:
        fig.text(x + dx, y + 0.001, title, ha="left", va="bottom", fontsize=tsize,
                 fontweight="bold", color=C["ink"])


def p_text(p):
    if p is None or (isinstance(p, float) and not np.isfinite(p)):
        return "n.a."
    if p < 1e-4:
        return "P = %.1e" % p
    if p < 0.001:
        return "P = %.2e" % p
    if p < 0.01:
        return "P = %.3f" % p
    return "P = %.2f" % p


def stars(p):
    if p is None or (isinstance(p, float) and not np.isfinite(p)):
        return ""
    return "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "ns"))


def confidence_ellipse(ax, x, y, n_std=1.85, color="#5B8DB8", alpha=0.09, lw=0.85, ls="-"):
    """Smooth covariance ellipse (cleaner and less jagged than convex hulls)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 4:
        return
    cov = np.cov(x, y)
    if not np.all(np.isfinite(cov)):
        return
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    vals = np.maximum(vals, 1e-9)
    theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    w, h = 2.0 * n_std * np.sqrt(vals)
    ell_fill = Ellipse((np.mean(x), np.mean(y)), width=w, height=h, angle=theta,
                       facecolor=color, edgecolor="none", alpha=alpha, zorder=1)
    ell_edge = Ellipse((np.mean(x), np.mean(y)), width=w, height=h, angle=theta,
                       facecolor="none", edgecolor=color, lw=lw, ls=ls, alpha=0.82, zorder=2)
    ax.add_patch(ell_fill)
    ax.add_patch(ell_edge)


def half_violin(ax, center, values, side="left", color="#5B8DB8", width=0.22, alpha=0.45):
    from scipy.stats import gaussian_kde
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if len(v) < 5 or v.std() < 1e-9:
        return
    kde = gaussian_kde(v)
    grid = np.linspace(v.min() - 0.35 * v.std(), v.max() + 0.35 * v.std(), 100)
    dens = kde(grid)
    dens = dens / (dens.max() + 1e-12) * width
    x = center + (-dens if side == "left" else dens)
    ax.fill_betweenx(grid, center, x, color=color, alpha=alpha, lw=0, zorder=2)
    ax.plot(x, grid, color=color, lw=0.6, alpha=0.92, zorder=3)


def get_paths():
    """Resolve study root (ra_koa_study) and output folder A."""
    script_dir = os.path.dirname(os.path.abspath(__file__))
    a_dir = os.path.dirname(script_dir)
    study_root = os.path.dirname(a_dir)
    return {
        "STUDY_ROOT": study_root,
        "RES": os.path.join(study_root, "results"),
        "DATA": os.path.join(study_root, "data"),
        "A_DIR": a_dir,
        "OUT_FIG": os.path.join(a_dir, "02_Figures"),
        "OUT_PREV": os.path.join(a_dir, "preview_png"),
        "OUT_ASSET": os.path.join(a_dir, "assets"),
    }


def _flatten_rgb(path):
    """Re-save an image without an alpha channel (journals require RGB, no alpha)."""
    from PIL import Image
    im = Image.open(path)
    if im.mode in ("RGBA", "LA", "P"):
        im = im.convert("RGBA")
        bg = Image.new("RGB", im.size, (255, 255, 255))
        bg.paste(im, mask=im.split()[-1])
        im = bg
    elif im.mode != "RGB":
        im = im.convert("RGB")
    dpi = im.info.get("dpi", (600, 600))
    if str(path).lower().endswith(".tif"):
        im.save(path, dpi=dpi, compression="tiff_lzw")
    else:
        im.save(path, dpi=dpi)


def save_main(fig, stem, dpi=600, tight=False):
    """Save 600 dpi LZW TIF to A/02_Figures and PNG preview to A/preview_png."""
    p = get_paths()
    os.makedirs(p["OUT_FIG"], exist_ok=True)
    os.makedirs(p["OUT_PREV"], exist_ok=True)
    tif = os.path.join(p["OUT_FIG"], stem + ".tif")
    png = os.path.join(p["OUT_PREV"], stem + ".png")
    bbox = "tight" if tight else None
    fig.savefig(png, dpi=dpi, bbox_inches=bbox, facecolor="white")
    fig.savefig(tif, dpi=dpi, bbox_inches=bbox, facecolor="white",
                pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    _flatten_rgb(tif)
    _flatten_rgb(png)
    print(f"[saved] {tif} + preview PNG")
    return tif, png


def save_png_only(fig, stem, dpi=600, tight=True):
    """Save high-res PNG to A/02_Figures (for Supplementary S11-S14 & GraphicalAbstract)."""
    p = get_paths()
    os.makedirs(p["OUT_FIG"], exist_ok=True)
    png = os.path.join(p["OUT_FIG"], stem + ".png")
    bbox = "tight" if tight else None
    fig.savefig(png, dpi=dpi, bbox_inches=bbox, facecolor="white", pad_inches=0.04)
    plt.close(fig)
    _flatten_rgb(png)
    print(f"[saved] {png}")
    return png
