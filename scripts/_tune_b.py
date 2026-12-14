
P = "ra_koa_study/scripts/generate_manuscript_figures.py"
s = open(P, encoding="utf-8").read()

# 1) sender order: RA group then KOA group, each by total score
s = s.replace(
'''    sender_tot = cc.groupby("Sender")["Comm_Score"].sum().sort_values(ascending=False)
    senders = list(sender_tot.index)''',
'''    _tot = cc.groupby("Sender")["Comm_Score"].sum()
    _ra = sorted([x for x in _tot.index if x.startswith("RA")], key=lambda x: -_tot[x])
    _koa = sorted([x for x in _tot.index if x.startswith("KOA")], key=lambda x: -_tot[x])
    sender_tot = _tot.loc[_ra + _koa]
    senders = list(sender_tot.index)''')

# 2) middle nodes as rounded bars instead of circles
s = s.replace(
'''        axs.scatter([x1], [(lo+hi)/2], s=42 + 60 * pair_tot[p] / pair_tot.max(), color=col,
                    edgecolors="white", lw=1.0, zorder=5)''',
'''        _h = 0.018 + 0.020 * pair_tot[p] / pair_tot.max()
        axs.add_patch(mpatches.FancyBboxPatch((x1-0.008, (lo+hi)/2 - _h/2), 0.016, _h,
                      boxstyle="round,pad=0.0004,rounding_size=0.006", fc=col, ec="white", lw=0.8, zorder=5))''')

# 3) faint guides in the dot panel at each pair row
s = s.replace(
'''    for p in pairs:
        row = agg[agg["Pair"] == p].iloc[0]
        lo, hi = p_pos[p]
        axd.scatter(row["comm_max"], (lo+hi)/2,''',
'''    for p in pairs:
        row = agg[agg["Pair"] == p].iloc[0]
        lo, hi = p_pos[p]
        axd.axhline((lo+hi)/2, color="#E2E8F0", lw=0.7, zorder=0)
        axd.scatter(row["comm_max"], (lo+hi)/2,''')

# 4) legend spacing
s = s.replace('    cax = axl.inset_axes([0.02, 0.58, 0.36, 0.30])', '    cax = axl.inset_axes([0.02, 0.62, 0.32, 0.26])')
s = s.replace('cb = fig.colorbar(sm, cax=cax); cb.set_label("Receptor+ chondrocytes (%)", fontsize=7.6)',
              'cb = fig.colorbar(sm, cax=cax); cb.set_label("Receptor+ chondrocytes (%)", fontsize=7.2, labelpad=3)')
s = s.replace('axl.text(0.02, 0.48, "Sender states", fontsize=7.8, fontweight="bold", transform=axl.transAxes)',
              'axl.text(0.02, 0.42, "Sender states", fontsize=7.6, fontweight="bold", transform=axl.transAxes)')
s = s.replace('axl.scatter([0.10], [0.38 - j*0.075], s=45 + 55*(k-1), color="#334155", transform=axl.transAxes, clip_on=False)',
              'axl.scatter([0.10], [0.32 - j*0.070], s=45 + 55*(k-1), color="#334155", transform=axl.transAxes, clip_on=False)')
s = s.replace('axl.text(0.22, 0.38 - j*0.075, str(k), fontsize=7.2, va="center", transform=axl.transAxes)',
              'axl.text(0.24, 0.32 - j*0.070, str(k), fontsize=7.2, va="center", transform=axl.transAxes)')
open(P, "w", encoding="utf-8").write(s)
import ast; ast.parse(s); print("layout tuned; syntax OK")
