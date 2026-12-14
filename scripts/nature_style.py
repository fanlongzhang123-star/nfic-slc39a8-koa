
"""Shared publication style for the RA/KOA manuscript figures (v2).

Design goals
------------
* Physical size = print size (180 mm double column).  Fonts are therefore
  specified in true points at final scale: base 7 pt, secondary 6 pt,
  ticks 6 pt.  At 180 mm the 7 pt base is the smallest size that still
  satisfies the 5-6 pt floor of most journals.
* One colour per entity, reused across every panel and every figure.
* Panel labels: bold uppercase letter, outside the axes box, optional short
  title in bold on the same line (no trailing period).
* Export: 600 dpi PNG for review and LZW TIF for submission.
"""
import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.ticker import MaxNLocator

MM = 1 / 25.4
PANEL_W = 180 * MM          # double-column width in inches

# ---------------------------------------------------------------- palette ---
C = dict(
    # disease continuum (sequential severity, colour-blind safe)
    normal="#8A9099", oa="#6FA8C7", koa_low="#5B9BD5", koa_high="#E0A33E",
    arthralgia="#9A8FC0", ua="#C07FA8", ra_early="#C9564F", ra_late="#7E2B2B",
    ra="#B23A32",
    # molecules (threaded through the whole paper)
    nfic="#1B7F74", slc39a8="#3B5BA5", s100a9="#A63A32",
    mmp="#6B5B95", sox9="#2E7D5B", tgfb="#8A6D3B",
    # ligands
    tasq="#2C5F9E", melox="#B8564C", defer="#3E8B68",
    # utility
    ink="#1A1A1A", mid="#5C6470", light="#B9C0C8", pale="#E8EBEE",
    grid="#E5E8EB", accent="#B8860B", white="#FFFFFF",
)

def lig_color(name):
    n = str(name).lower()
    if "tasq" in n:
        return C["tasq"]
    if "melox" in n:
        return C["melox"]
    if "defer" in n:
        return C["defer"]
    return C["mid"]


def cat_color(cat):
    c = str(cat)
    if "S100A9" in c:
        return C["s100a9"]
    if "NSAID" in c:
        return "#C77B33"
    if "DMARD" in c or "JAKi" in c:
        return "#3F6FA8"
    if "Chelator" in c:
        return "#7A5EA8"
    return "#5E8C68"


# -------------------------------------------------------------- base style --
def apply_style(base=7.0, small=6.0, tiny=5.6):
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": base,
        "axes.titlesize": base,
        "axes.titleweight": "bold",
        "axes.labelsize": base,
        "axes.labelpad": 2.0,
        "axes.linewidth": 0.55,
        "axes.edgecolor": "#333333",
        "axes.labelcolor": C["ink"],
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": small,
        "ytick.labelsize": small,
        "xtick.major.size": 2.4,
        "xtick.major.width": 0.55,
        "ytick.major.size": 2.4,
        "ytick.major.width": 0.55,
        "xtick.color": "#333333",
        "ytick.color": "#333333",
        "xtick.major.pad": 1.8,
        "ytick.major.pad": 1.8,
        "legend.fontsize": small,
        "legend.frameon": False,
        "legend.handlelength": 1.1,
        "legend.handletextpad": 0.5,
        "legend.labelspacing": 0.28,
        "legend.borderaxespad": 0.3,
        "legend.columnspacing": 0.9,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "savefig.dpi": 600,
        "savefig.bbox": None,
        "savefig.pad_inches": 0.01,
        "mathtext.default": "regular",
        "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "lines.linewidth": 0.9,
        "patch.linewidth": 0.4,
    })
    return base, small, tiny


def hide_ticks(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])


def soft_grid(ax, axis="y", color=None):
    ax.grid(axis=axis, color=color or C["grid"], lw=0.45, zorder=0)
    ax.set_axisbelow(True)


def panel(ax, letter, title=None, dx=-0.13, dy=1.045, size=None, tsize=None, tdx=0.062):
    """Bold uppercase panel letter outside the axes, optional short title."""
    fs = size or 8.2
    ax.text(dx, dy, letter, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=fs, fontweight="bold", color=C["ink"])
    if title:
        ax.text(dx + tdx, dy - 0.004, title, transform=ax.transAxes,
                ha="left", va="bottom", fontsize=tsize or 7.0,
                fontweight="bold", color=C["ink"])


def letter_only(fig, ax, letter, dx=-0.10, dy=1.02):
    ax.text(dx, dy, letter, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=8.4, fontweight="bold", color=C["ink"])


def sig_bracket(ax, x1, x2, y, text, h=None, fs=5.6, color=None):
    """Compact significance bracket above two x positions."""
    h = h if h is not None else (ax.get_ylim()[1] - ax.get_ylim()[0]) * 0.018
    col = color or C["mid"]
    ax.plot([x1, x1, x2, x2], [y - h, y, y, y - h], lw=0.55, color=col,
            clip_on=False, solid_capstyle="butt")
    ax.text((x1 + x2) / 2, y + h * 0.35, text, ha="center", va="bottom",
            fontsize=fs, color=col, clip_on=False)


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


def save(fig, out_dir, stem, art_dir=None, tif_dir=None, dpi=600):
    os.makedirs(out_dir, exist_ok=True)
    png = os.path.join(out_dir, stem + ".png")
    fig.savefig(png, dpi=dpi, bbox_inches=None)
    if tif_dir:
        os.makedirs(tif_dir, exist_ok=True)
        tif = os.path.join(tif_dir, stem + ".tif")
        fig.savefig(tif, dpi=dpi, bbox_inches=None, pil_kwargs={"compression": "tiff_lzw"})
    if art_dir:
        import shutil
        os.makedirs(art_dir, exist_ok=True)
        shutil.copy2(png, os.path.join(art_dir, stem + ".png"))
    plt.close(fig)
    print("saved", png)
    return png


def seq_cmap():
    return mpl.colors.LinearSegmentedColormap.from_list(
        "ink_seq", ["#F2F5F7", "#CFE0EA", "#8FB6CE", "#4C7FA4", "#1F4A6B"])


def div_cmap():
    return mpl.colors.LinearSegmentedColormap.from_list(
        "ink_div", ["#2C4E7A", "#7BA0C4", "#F2F2F2", "#D89A86", "#8E3B2F"])


def hull(ax, x, y, color, alpha=0.08, lw=0.55):
    """Convex hull envelope for a point cloud (group identity, not decoration)."""
    from scipy.spatial import ConvexHull
    pts = np.c_[np.asarray(x, float), np.asarray(y, float)]
    if len(pts) < 3:
        return
    try:
        h = ConvexHull(pts)
    except Exception:
        return
    poly = pts[h.vertices]
    ax.fill(poly[:, 0], poly[:, 1], color=color, alpha=alpha, lw=0, zorder=1)
    ax.plot(np.r_[poly[:, 0], poly[0, 0]], np.r_[poly[:, 1], poly[0, 1]],
            color=color, lw=lw, alpha=0.8, zorder=2)


def half_violin(ax, center, values, side="left", color="#5B8DB8", width=0.32, alpha=0.55):
    """Half-violin (density) drawn left/right of a categorical position."""
    from scipy.stats import gaussian_kde
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if len(v) < 5 or v.std() < 1e-9:
        return
    kde = gaussian_kde(v)
    grid = np.linspace(v.min() - 0.35 * v.std(), v.max() + 0.35 * v.std(), 90)
    dens = kde(grid)
    dens = dens / (dens.max() + 1e-12) * width
    x = center + (-dens if side == "left" else dens)
    ax.fill_betweenx(grid, center, x, color=color, alpha=alpha, lw=0, zorder=2)
    ax.plot(x, grid, color=color, lw=0.5, alpha=0.9, zorder=3)
