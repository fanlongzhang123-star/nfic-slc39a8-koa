
import sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

BOX = (2650, 2100, 4440, 2960)   # x0, y0, x1, y1
W = BOX[2] - BOX[0]; H = BOX[3] - BOX[1]
fig = plt.figure(figsize=(W/300, H/300), dpi=300)
ax = fig.add_axes([0.1464, 0.1047, 0.8279, 0.6813])

lig = ["Tasquinimod", "Meloxicam", "Deferasirox"]
R1 = [-137.8, -195.5, -226.6]; S1 = [42.2, 30.1, 14.6]
R2 = [-201.4, -195.1, -233.9]; S2 = [17.3, 18.0, 15.2]
DARK = ["#2B57A1", "#B62436", "#27815B"]
LIGHT = ["#8EA6CD", "#D88B94", "#8CBCA8"]

x = np.arange(3); w = 0.34
b1 = ax.bar(x - w/2, R1, width=w, color=DARK, edgecolor="white", lw=0.8,
            yerr=S1, capsize=5, error_kw=dict(lw=1.4, ecolor="#334155"))
b2 = ax.bar(x + w/2, R2, width=w, color=LIGHT, edgecolor="#4B5563", lw=0.9, hatch="//",
            yerr=S2, capsize=5, error_kw=dict(lw=1.4, ecolor="#334155"))
for xi, v, s in list(zip(x - w/2, R1, S1)) + list(zip(x + w/2, R2, S2)):
    ax.text(xi, v - s - 8, f"{v:.0f}", ha="center", va="top", fontsize=12.5, fontweight="bold", color="#1F2937")

ax.axhline(0, color="black", lw=1.2)
ax.set_xticks(x)
ax.set_xticklabels(lig, fontsize=13, fontweight="bold")
for t, c in zip(ax.get_xticklabels(), DARK):
    t.set_color(c)
ax.set_ylim(-290, 25)
ax.set_yticks([-250, -200, -150, -100, -50, 0])
ax.tick_params(axis="y", labelsize=13)
ax.set_ylabel("MM interaction energy\n(kJ/mol)", fontsize=13)
ax.grid(axis="y", color="#E5E7EB", lw=0.8)
ax.set_axisbelow(True)
for sp in ["top", "right"]:
    ax.spines[sp].set_visible(False)
for sp in ["left", "bottom"]:
    ax.spines[sp].set_color("#4B5563")
ax.text(0.99, 0.02, "Coulomb + Lennard-Jones; not MM/PBSA", transform=ax.transAxes,
        ha="right", va="bottom", fontsize=10.5, color="#6B7280")
fig.text(0.128, 0.935, "D  Ligand-receptor interaction energy (R1 solid, R2 hatched)",
         fontsize=14, fontweight="bold", ha="left", va="center", color="black")
fig.savefig("../_s6_panelD.png", dpi=300, facecolor="white")
print("panel", W, H)

base = Image.open("supplementary_materials/FigureS6_MembraneMD_Story.png").convert("RGB")
panel = Image.open("../_s6_panelD.png").convert("RGB").resize((W, H), Image.LANCZOS)
base.paste(panel, (BOX[0], BOX[1]))
base.save("../_S6_test.png")
print("composited")
