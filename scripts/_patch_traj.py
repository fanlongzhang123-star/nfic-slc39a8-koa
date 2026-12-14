
import sys
sys.stdout.reconfigure(encoding="utf-8")
P = "scripts/generate_manuscript_figures.py"
t = open(P, encoding="utf-8").read()
new_fn = r'''    def _trajectory(ax, df, pt_col, genes, title, rho_key):
        x = df[pt_col].values.astype(float)
        x = (x - np.nanmin(x)) / (np.nanmax(x) - np.nanmin(x) + 1e-8)
        edges = np.unique(np.quantile(x, np.linspace(0.0, 1.0, 19)))
        edges[0] -= 1e-9
        edges[-1] += 1e-9
        nb = len(edges) - 1
        centers = 0.5 * (edges[:-1] + edges[1:])
        rng = np.random.default_rng(11)
        for g, col in genes:
            y = df[g].values.astype(float)
            ok = np.isfinite(x) & np.isfinite(y)
            xs, ys = x[ok], y[ok]
            mu = np.full(nb, np.nan)
            blo = np.full(nb, np.nan)
            bhi = np.full(nb, np.nan)
            for _i in range(nb):
                _m = (xs >= edges[_i]) & (xs < edges[_i + 1])
                if _m.sum() >= 15:
                    _v = ys[_m]
                    mu[_i] = _v.mean()
                    _bs = np.array([rng.choice(_v, len(_v), replace=True).mean() for _ in range(200)])
                    blo[_i], bhi[_i] = np.percentile(_bs, [2.5, 97.5])
            _good = np.isfinite(mu)
            _m0, _s0 = np.nanmean(mu), np.nanstd(mu) + 1e-8
            zz = (mu - _m0) / _s0
            zo_lo = (blo - _m0) / _s0
            zo_hi = (bhi - _m0) / _s0
            ax.fill_between(centers[_good], zo_lo[_good], zo_hi[_good], color=col, alpha=0.18, lw=0, zorder=2)
            fo = lowess(zz[_good], centers[_good], frac=0.5, return_sorted=True)
            ax.scatter(centers[_good], zz[_good], s=16, color=col, edgecolors="white", lw=0.6, zorder=3)
            rho = pt_corr.loc[g, rho_key] if (g in pt_corr.index and rho_key in pt_corr.columns) else np.nan
            lab = f"{g} ($\\rho$={rho:+.2f})" if np.isfinite(rho) else g
            ax.plot(fo[:, 0], fo[:, 1], color=col, lw=2.6, zorder=4, label=lab)
        ax.set_xlim(0.0, 1.0)
        ax.set_xlabel("Normalized diffusion pseudotime")
        ax.set_ylabel("Expression trajectory (z-score of bin means)")
        ax.set_title(title, loc="left", pad=8)
        ax.legend(loc="best", ncol=1, frameon=True, fontsize=7.4, handlelength=1.6)
        ax.grid(alpha=0.22)

'''
i = t.index("    def _trajectory(ax, df, pt_col, genes, title, rho_key):")
j = t.index("    ax4 = fig.add_subplot(gs[2, 0])")
t = t[:i] + new_fn + t[j:]
t = t.replace('[("NFIC", "#0F766E"), ("SLC39A8", "#2563EB"), ("S100A9", "#DC2626"), ("BATF", "#7C3AED")]',
              '[("NFIC", "#0F766E"), ("SLC39A8", "#2563EB"), ("S100A9", "#DC2626")]')
t = t.replace('[("SLC39A8", "#2563EB"), ("MMP13", "#92400E"), ("NFIC", "#0F766E"), ("SOX9", "#059669")]',
              '[("SLC39A8", "#2563EB"), ("SOX9", "#059669"), ("NFIC", "#0F766E")]')
open(P, "w", encoding="utf-8").write(t)
print("ok")
