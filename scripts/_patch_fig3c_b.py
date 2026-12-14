
# -*- coding: utf-8 -*-
import re, ast
P = "ra_koa_study/scripts/generate_manuscript_figures.py"
src = open(P, encoding="utf-8").read()
start = src.index("def _panel_c_go_sankey(")
end = src.index("def make_figure3():")
old = src[start:end]

NEW = '''def _panel_c_crosstalk(fig, slot):
    """Figure 3C: synovial sender states -> prioritized ligand-receptor pairs -> damaged chondrocyte,
    with a ranked dot panel (communication score, sender support, receptor detection)."""
    import textwrap
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.cm import ScalarMappable

    ccc = pd.read_csv(os.path.join(RES, "scrna/scrna_cell_cell_communication.csv"))
    cc = ccc[(ccc["Receiver"] == "Damaged_Chondrocyte") & (ccc["Lig_In_CandSet1"])].copy()
    agg = (cc.groupby(["Ligand", "Receptor"])
             .agg(comm_max=("Comm_Score", "max"), comm_sum=("Comm_Score", "sum"),
                  n_send=("Sender", "nunique"), rec_pct=("Rec_Pct", "mean"))
             .reset_index().sort_values("comm_max", ascending=False).reset_index(drop=True))
    agg["Pair"] = agg["Ligand"] + "\u2013" + agg["Receptor"]
    agg.to_csv(os.path.join(RES, "stage3/stage3_crosstalk_pairs.csv"), index=False)
    pairs = agg["Pair"].tolist()

    name_map = {"RA_Syn_Macro": "RA macro", "KOA_Syn_Macro": "KOA macro", "RA_Syn_Tcell": "RA T cell",
                "KOA_Syn_Tcell": "KOA T cell", "RA_Syn_FLS": "RA FLS", "KOA_Syn_FLS": "KOA FLS"}
    cc["Disease"] = np.where(cc["Sender"].str.startswith("RA"), "RA", "KOA")
    cc["Pair"] = cc["Ligand"] + "\u2013" + cc["Receptor"]
    cc = cc[cc["Pair"].isin(pairs)]
    dis_col = {"RA": "#DC2626", "KOA": "#2563EB"}
    sender_tot = cc.groupby("Sender")["Comm_Score"].sum().sort_values(ascending=False)
    senders = list(sender_tot.index)
    pair_tot = cc.groupby("Pair")["Comm_Score"].sum().reindex(pairs)

    sub = slot.subgridspec(1, 3, width_ratios=[2.35, 1.05, 0.30], wspace=0.22)
    axs = fig.add_subplot(sub[0, 0]); axd = fig.add_subplot(sub[0, 1]); axl = fig.add_subplot(sub[0, 2])
    axs.set_xlim(0, 1); axs.set_ylim(0, 1); axs.axis("off"); axd.set_ylim(0, 1)

    gap = 0.012
    def _stack(w):
        span = 1 - gap * (len(w) - 1)
        pos, y = {}, 1.0
        for k, v in w.items():
            h = span * v / sum(w.values()); pos[k] = (y - h, y); y -= h + gap
        return pos
    s_pos = _stack(sender_tot.to_dict())
    p_pos = _stack({p: 0.55 + pair_tot[p] for p in pairs})
    x0, x1, x2 = 0.10, 0.56, 0.86
    s_cur = {k: v[1] for k, v in s_pos.items()}
    p_in = {k: v[1] for k, v in p_pos.items()}

    def _ribbon(xa, xb, ya0, ya1, yb0, yb1, color, alpha=0.36):
        t = np.linspace(0, 1, 90); dx = (xb - xa) / 3.0
        xs = (1-t)**3*xa + 3*(1-t)**2*t*(xa+dx) + 3*(1-t)*t**2*(xb-dx) + t**3*xb
        def ys(a, b):
            return (1-t)**3*a + 3*(1-t)**2*t*a + 3*(1-t)*t**2*b + t**3*b
        axs.fill_between(xs, ys(ya0, yb0), ys(ya1, yb1), color=color, alpha=alpha, lw=0, zorder=2)

    for _, r in cc.sort_values(["Sender", "Comm_Score"], ascending=[True, False]).iterrows():
        s, p = r["Sender"], r["Pair"]
        hs = (s_pos[s][1] - s_pos[s][0]) * r["Comm_Score"] / sender_tot[s]
        hp = (p_pos[p][1] - p_pos[p][0]) * r["Comm_Score"] / pair_tot[p]
        _ribbon(x0, x1, s_cur[s]-hs, s_cur[s], p_in[p]-hp, p_in[p], dis_col[r["Disease"]])
        s_cur[s] -= hs; p_in[p] -= hp
    p_out = {k: v[1] for k, v in p_pos.items()}
    rec_cur = 1.0
    for _, r in cc.sort_values(["Disease", "Comm_Score"], ascending=[True, False]).iterrows():
        hp = (p_pos[r["Pair"]][1] - p_pos[r["Pair"]][0]) * r["Comm_Score"] / pair_tot[r["Pair"]]
        hr = r["Comm_Score"] / cc["Comm_Score"].sum()
        _ribbon(x1, x2, p_out[r["Pair"]]-hp, p_out[r["Pair"]], rec_cur-hr, rec_cur, dis_col[r["Disease"]], alpha=0.26)
        p_out[r["Pair"]] -= hp; rec_cur -= hr

    for s, (lo, hi) in s_pos.items():
        col = dis_col["RA" if s.startswith("RA") else "KOA"]
        axs.add_patch(mpatches.FancyBboxPatch((x0-0.016, lo), 0.013, hi-lo,
                      boxstyle="round,pad=0.0006,rounding_size=0.006", fc=col, ec="none", zorder=4))
        axs.text(x0-0.022, (lo+hi)/2, name_map.get(s, s.replace("_", " ")), ha="right", va="center",
                 fontsize=8.4, fontweight="bold", color=col)
    for p, (lo, hi) in p_pos.items():
        sub2 = cc[cc["Pair"] == p]
        col = dis_col["RA" if sub2["Disease"].eq("RA").sum() >= sub2["Disease"].eq("KOA").sum() else "KOA"]
        axs.scatter([x1], [(lo+hi)/2], s=42 + 60 * pair_tot[p] / pair_tot.max(), color=col,
                    edgecolors="white", lw=1.0, zorder=5)
        axs.text(x1 + 0.022, (lo+hi)/2, p, ha="left", va="center", fontsize=8.2, color="#0F172A")
    axs.add_patch(mpatches.FancyBboxPatch((x2, 0.0), 0.02, 1.0,
                  boxstyle="round,pad=0.0006,rounding_size=0.008", fc="#FEF3C7", ec="#D97706", lw=0.9, zorder=3))
    axs.text(x2 + 0.030, 0.5, "Damaged\nchondrocyte", ha="left", va="center", fontsize=8.4,
             fontweight="bold", color="#92400E")

    cmap = LinearSegmentedColormap.from_list("recpct", ["#E0F2FE", "#7DD3FC", "#0369A1"])
    norm = Normalize(vmin=float(agg["rec_pct"].min()), vmax=float(agg["rec_pct"].max()))
    for p in pairs:
        row = agg[agg["Pair"] == p].iloc[0]
        lo, hi = p_pos[p]
        axd.scatter(row["comm_max"], (lo+hi)/2, s=45 + 55*(row["n_send"]-1),
                    color=cmap(norm(row["rec_pct"])), edgecolors="white", lw=0.9, zorder=5)
    axd.set_xlim(0.30, 1.32); axd.set_yticks([])
    axd.set_xlabel("Communication score", fontsize=8.4)
    axd.grid(axis="x", alpha=0.25)
    for sp in ("top", "right", "left"):
        axd.spines[sp].set_visible(False)

    sm = ScalarMappable(norm=norm, cmap=cmap); sm.set_array([])
    cax = axl.inset_axes([0.02, 0.58, 0.36, 0.30])
    cb = fig.colorbar(sm, cax=cax); cb.set_label("Receptor+ chondrocytes (%)", fontsize=7.6)
    cb.ax.tick_params(labelsize=6.8)
    axl.text(0.02, 0.48, "Sender states", fontsize=7.8, fontweight="bold", transform=axl.transAxes)
    for j, k in enumerate([1, 2, 3]):
        axl.scatter([0.10], [0.38 - j*0.075], s=45 + 55*(k-1), color="#334155", transform=axl.transAxes, clip_on=False)
        axl.text(0.22, 0.38 - j*0.075, str(k), fontsize=7.2, va="center", transform=axl.transAxes)
    axl.axis("off")
    axs.set_title("C. Synovial immune-to-chondrocyte crosstalk: six prioritized ligand-receptor pairs",
                  loc="left", pad=6, fontsize=10.6, fontweight="bold")


'''
src = src[:start] + NEW + src[end:]
# point panel C at the new helper
src = src.replace("_panel_c_go_sankey(fig, gs[1, :])", "_panel_c_crosstalk(fig, gs[1, :])")
# retitle panel C comment
src = src.replace("# Panel C: GO enrichment Sankey-bubble of the prioritized ligand-receptor genes",
                  "# Panel C: crosstalk Sankey + ranked dot panel")
open(P, "w", encoding="utf-8").write(src)
ast.parse(src)
print("replaced helper; syntax OK; refs:", src.count("_panel_c_crosstalk"))
