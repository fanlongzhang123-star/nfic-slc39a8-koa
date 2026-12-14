
import io, re, sys
sys.stdout.reconfigure(encoding="utf-8")
P = "scripts/generate_manuscript_figures.py"
text = open(P, encoding="utf-8").read()
orig = text

def between(t, a, b, new):
    i = t.index(a); j = t.index(b, i)
    return t[:i] + new + t[j:]

def raw_block(s):
    return s

# ---------------- FIG 2: label placement + pathway filter ----------------
fig2_labels = r'''    tf_offsets = {
        "NFIC": (-70, -10), "RXRA": (28, -30), "NR2F2": (24, 28), "CEBPB": (30, 18),
        "KLF4": (-38, 30), "BATF": (-52, 30), "STAT2": (26, -26),
    }
    for _, r in con_tf.iterrows():
        tfn = r["TF"]
        dxy = tf_offsets.get(tfn, (24, 16))
        is_key = tfn in ("NFIC", "BATF")
        ax3.annotate(
            f"{tfn} ({int(r['Cand_Hits'])} hits)" if is_key else tfn,
            xy=(r["RNA_RA_ActDiff"], r["RNA_HighVsLowKOA_ActDiff"]),
            xytext=dxy, textcoords="offset points",
            fontsize=8.2 if is_key else 7.8,
            fontweight="bold" if is_key else "normal",
            color="#92400E" if is_key else "#0F172A",
            ha="left" if dxy[0] >= 0 else "right",
            va="bottom" if dxy[1] >= 0 else "top",
            bbox=dict(boxstyle="round,pad=0.18", fc="#FEF3C7" if is_key else "white",
                      ec="#D97706" if is_key else "none", alpha=0.92),
            arrowprops=dict(arrowstyle="-", color="#475569", lw=0.8, shrinkA=1, shrinkB=7),
        )
'''
text = between(text, '    tf_offsets = {', '    ax3.set_xlim(-1.08, 1.0)', fig2_labels)

fig2_filter = r'''    _infect = ("infection", "leishmaniasis", "tuberculosis", "malaria", "chagas", "amoebiasis",
               "hepatitis", "influenza", "measles", "legionellosis", "pertussis", "salmonella",
               "shigellosis", "yersinia", "toxoplasmosis", "prion", "epstein", "htlv",
               "cytomegalovirus", "viral", "bacterial", "staphylococcus")
    pw = pw[~pw["Term"].str.lower().apply(lambda t: any(k in t for k in _infect))].copy()
'''
anchor = '    pw_sub = pw.sort_values(["adjP", "OddsRatio"], ascending=[True, False]).head(12).copy()'
assert anchor in text
text = text.replace(anchor, fig2_filter + anchor, 1)

# ---------------- FIG 3: layout, title, panels C/D/E ----------------
text = text.replace(
    '    fig = plt.figure(figsize=(16.0, 12.0))\n    gs = fig.add_gridspec(2, 2, hspace=0.36, wspace=0.30)',
    '    fig = plt.figure(figsize=(16.5, 15.6))\n    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 0.80, 0.86], hspace=0.34, wspace=0.26)', 1)
text = text.replace('"B. Single-Cell Localization of Option A Targets & Hubs"',
                    '"B. Single-Cell Localization of Prioritized Regulators and Effectors"', 1)

fig3_ce = r'''    # Panel C: Sankey-bubble crosstalk from synovium to damaged chondrocyte
    ax3 = fig.add_subplot(gs[1, :])
    cc = ccc[(ccc["Receiver"] == "Damaged_Chondrocyte") & (ccc["Lig_In_CandSet1"])].copy()
    cc = cc.sort_values("Comm_Score", ascending=False).head(9).reset_index(drop=True)
    cc["Disease"] = np.where(cc["Sender"].str.startswith("RA"), "RA", "KOA")
    dis_col = {"RA": "#DC2626", "KOA": "#2563EB"}
    cc["Pair"] = cc["Ligand"] + r" $\rightarrow$ " + cc["Receptor"]
    senders = cc.groupby("Sender")["Comm_Score"].sum().sort_values(ascending=False)
    pairs = cc.groupby("Pair")["Comm_Score"].sum().sort_values(ascending=False)
    total = cc["Comm_Score"].sum()
    gap = 0.028

    def _stack(tot):
        span = 1.0 - gap * (len(tot) - 1)
        pos, y = {}, 1.0
        for k, v in tot.items():
            h = span * v / tot.sum()
            pos[k] = (y - h, y)
            y -= h + gap
        return pos

    s_pos, p_pos = _stack(senders), _stack(pairs)
    x0, x1, x2 = 0.13, 0.47, 0.86

    def _ribbon(xa, xb, ya0, ya1, yb0, yb1, color, alpha=0.38):
        t = np.linspace(0, 1, 80)
        dx = (xb - xa) / 3.0
        xs = (1-t)**3*xa + 3*(1-t)**2*t*(xa+dx) + 3*(1-t)*t**2*(xb-dx) + t**3*xb
        def _ys(a, b):
            return (1-t)**3*a + 3*(1-t)**2*t*a + 3*(1-t)*t**2*b + t**3*b
        ax3.fill_between(xs, _ys(ya0, yb0), _ys(ya1, yb1), color=color, alpha=alpha, lw=0, zorder=2)

    s_cur = {k: v[1] for k, v in s_pos.items()}
    p_in = {k: v[1] for k, v in p_pos.items()}
    for _, r in cc.sort_values(["Sender", "Comm_Score"], ascending=[True, False]).iterrows():
        s, p = r["Sender"], r["Pair"]
        hs = (s_pos[s][1] - s_pos[s][0]) * r["Comm_Score"] / senders[s]
        hp = (p_pos[p][1] - p_pos[p][0]) * r["Comm_Score"] / pairs[p]
        _ribbon(x0, x1, s_cur[s]-hs, s_cur[s], p_in[p]-hp, p_in[p], dis_col[r["Disease"]])
        s_cur[s] -= hs
        p_in[p] -= hp
    p_out = {k: v[1] for k, v in p_pos.items()}
    rec_cur = 1.0
    for _, r in cc.sort_values(["Disease", "Comm_Score"], ascending=[True, False]).iterrows():
        hp = (p_pos[r["Pair"]][1] - p_pos[r["Pair"]][0]) * r["Comm_Score"] / pairs[r["Pair"]]
        hr = r["Comm_Score"] / total
        _ribbon(x1, x2, p_out[r["Pair"]]-hp, p_out[r["Pair"]], rec_cur-hr, rec_cur,
                dis_col[r["Disease"]], alpha=0.30)
        p_out[r["Pair"]] -= hp
        rec_cur -= hr

    for s, (lo, hi) in s_pos.items():
        col = dis_col["RA" if s.startswith("RA") else "KOA"]
        ax3.add_patch(mpatches.FancyBboxPatch((x0-0.022, lo), 0.018, hi-lo,
                      boxstyle="round,pad=0.001,rounding_size=0.010",
                      fc=col, ec="none", alpha=0.95, zorder=4))
        ax3.text(x0-0.030, (lo+hi)/2, s.replace("_", " "), ha="right", va="center",
                 fontsize=8.6, fontweight="bold", color=col)
    pmax = pairs.max()
    for p, (lo, hi) in p_pos.items():
        sub = cc[cc["Pair"] == p]
        col = dis_col["RA" if sub["Disease"].eq("RA").any() else "KOA"]
        ax3.scatter([x1], [(lo+hi)/2], s=110 + 700*pairs[p]/pmax, color=col,
                    edgecolors="white", lw=1.4, zorder=5)
        ax3.text(x1+0.020, (lo+hi)/2, f"{p}  ({pairs[p]:.2f})", ha="left", va="center", fontsize=7.9,
                 bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.72), zorder=6)
        ax3.text(x1, (lo+hi)/2, f"{pairs[p]:.2f}", ha="center", va="center", fontsize=6.6,
                 color="white", fontweight="bold", zorder=7)
    ax3.add_patch(mpatches.FancyBboxPatch((x2, 0.0), 0.026, 1.0,
                  boxstyle="round,pad=0.001,rounding_size=0.012",
                  fc="#FEF3C7", ec="#D97706", lw=1.0, zorder=3))
    ax3.text(x2+0.038, 0.5, "Damaged\nchondrocyte", ha="left", va="center",
             fontsize=8.8, fontweight="bold", color="#92400E")
    ax3.set_xlim(-0.24, 1.02)
    ax3.set_ylim(-0.02, 1.02)
    ax3.axis("off")
    ax3.set_title("C. Synovial Immune to Damaged Chondrocyte Ligand-Receptor Crosstalk (Sankey-bubble)",
                  loc="left", pad=6)

    # Panels D & E: LOESS-smoothed pseudotime trajectories (split by tissue)
    from statsmodels.nonparametric.smoothers_lowess import lowess

    def _trajectory(ax, df, pt_col, genes, title, rho_key):
        x = df[pt_col].values.astype(float)
        x = (x - np.nanmin(x)) / (np.nanmax(x) - np.nanmin(x) + 1e-8)
        grid = np.linspace(0.0, 1.0, 140)
        rng = np.random.default_rng(11)
        for g, col in genes:
            y = df[g].values.astype(float)
            ok = np.isfinite(x) & np.isfinite(y)
            xs, ys = x[ok], y[ok]
            z = (ys - ys.mean()) / (ys.std() + 1e-8)
            ax.scatter(xs, z, s=2.2, color=col, alpha=0.10, lw=0, rasterized=True, zorder=1)
            fo = lowess(z, xs, frac=0.55, return_sorted=True)
            rho = pt_corr.loc[g, rho_key] if (g in pt_corr.index and rho_key in pt_corr.columns) else np.nan
            lab = f"{g} ($\\rho$={rho:+.2f})" if np.isfinite(rho) else g
            ax.plot(fo[:, 0], fo[:, 1], color=col, lw=2.7, zorder=4, label=lab)
            boots = []
            for _ in range(120):
                idx = rng.integers(0, len(xs), len(xs))
                fb = lowess(z[idx], xs[idx], frac=0.55, return_sorted=True)
                boots.append(np.interp(grid, fb[:, 0], fb[:, 1]))
            B = np.array(boots)
            ax.fill_between(grid, np.percentile(B, 2.5, axis=0), np.percentile(B, 97.5, axis=0),
                            color=col, alpha=0.16, lw=0, zorder=2)
        ax.set_xlim(0.0, 1.0)
        ax.set_ylim(-2.9, 2.9)
        ax.set_xlabel("Normalized Diffusion Pseudotime")
        ax.set_ylabel("Scaled Expression (Z-score)")
        ax.set_title(title, loc="left", pad=8)
        ax.legend(loc="upper right", ncol=1, frameon=True, fontsize=7.2, handlelength=1.6)
        ax.grid(alpha=0.22)

    ax4 = fig.add_subplot(gs[2, 0])
    mac = cache[cache["cell_type"] == "Macrophages_Monocytes"].dropna(subset=["Macro_DPT"]).copy()
    _trajectory(ax4, mac, "Macro_DPT",
                [("NFIC", "#0F766E"), ("SLC39A8", "#2563EB"), ("S100A9", "#DC2626"), ("BATF", "#7C3AED")],
                "D. Synovial Macrophage Pseudotime (naive to activated)", "Macro_DPT_Rho")

    ax5 = fig.add_subplot(gs[2, 1])
    chon = cache[cache["cell_type"] == "Chondrocytes"].dropna(subset=["Chon_DPT"]).copy()
    _trajectory(ax5, chon, "Chon_DPT",
                [("SLC39A8", "#2563EB"), ("MMP13", "#92400E"), ("NFIC", "#0F766E"), ("COL2A1", "#059669")],
                "E. Chondrocyte Pseudotime (intact to damaged)", "Chon_DPT_Rho")

'''
text = between(text, '    # Panel C: Macrophage Antigen Presentation', '    save_both(fig, "Figure3_', fig3_ce)

# ---------------- FIG 5: per-sample scatter on panel A ----------------
anchor5 = '    ax1.axvspan(1.5, 2.5, color="#FEF3C7", alpha=0.6, label="KOA Inflammatory Inflection")'
assert anchor5 in text
fig5_scatter = r'''    _rng5 = np.random.default_rng(7)
    for _j, _s in enumerate(stages):
        _v1 = expr_r.loc["NFIC", stage_lbl == _s].values
        _v2 = expr_r.loc["SLC39A8", stage_lbl == _s].values
        if len(_v1):
            ax1.scatter(_j + _rng5.uniform(-0.17, 0.17, len(_v1)), _v1, s=7, color="#1D4ED8",
                        alpha=0.28, lw=0, zorder=2)
        if len(_v2):
            ax1.scatter(_j + _rng5.uniform(-0.17, 0.17, len(_v2)), _v2, s=7, color="#DC2626",
                        alpha=0.28, lw=0, zorder=2)
'''
text = text.replace(anchor5, fig5_scatter + anchor5, 1)

open(P, "w", encoding="utf-8").write(text)
print("patched figs 2/3/5; delta chars", len(text) - len(orig))
