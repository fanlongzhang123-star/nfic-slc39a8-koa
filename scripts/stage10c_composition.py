"""Composition sensitivity for the NFIC / SLC39A8 contrasts (with SEs)."""
import os, json
import numpy as np, pandas as pd
import statsmodels.api as sm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(RES, "hardening")
os.makedirs(OUT, exist_ok=True)

expr = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_expr.csv.gz"), index_col=0)
meta = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_meta.csv")).set_index("GSM")
cib = pd.read_csv(os.path.join(RES, "stage2/GSE89408_cibersort.csv"), index_col=0).astype(float)
sub = pd.read_csv(os.path.join(RES, "stage2/GSE89408_oa_subtypes.csv")).set_index("GSM")
cib = cib.loc[:, cib.std() > 1e-6]

CONTRASTS = {
 "High_Inflam_vs_Low_Inflam_KOA": (sub[sub.KOA_Subtype=="High_Inflam_RA_like_KOA"].index,
                                   sub[sub.KOA_Subtype=="Low_Inflam_KOA"].index),
 "RA_vs_Normal": (meta[meta.group=="RA"].index, meta[meta.group=="Normal"].index),
}
SET4 = [c for c in ["Macrophages M1", "Macrophages M2", "Plasma cells",
                    "T cells CD4 memory activated"] if c in cib.columns]

def fit(y, grp, cov):
    X = sm.add_constant(np.c_[grp, cov] if cov is not None else grp)
    m = sm.OLS(y, X).fit()
    return float(m.params[1]), float(m.bse[1]), float(m.pvalues[1])

rows = []
for cname, (ic, ic2) in CONTRASTS.items():
    samples = list(ic) + list(ic2)
    grp = np.r_[np.ones(len(ic)), np.zeros(len(ic2))]
    for g in ["NFIC", "SLC39A8"]:
        y = expr.loc[g, samples].values.astype(float)
        b0, s0, p0 = fit(y, grp, None)
        cov4 = cib.loc[samples, SET4].values
        b4, s4, p4 = fit(y, grp, cov4)
        atts = []
        for c in cib.columns:
            cov = cib.loc[samples, [c]].values
            if cov.std() < 1e-9:
                continue
            try:
                b1, s1, p1 = fit(y, grp, cov)
                atts.append(((1 - b1 / b0) * 100, p1, c))
            except Exception:
                pass
        worst = max(atts, key=lambda a: abs(a[0])) if atts else (np.nan, np.nan, "")
        rows.append(dict(contrast=cname, gene=g, n=len(samples),
                         beta_unadj=b0, se_unadj=s0, p_unadj=p0,
                         beta_adj4=b4, se_adj4=s4, p_adj4=p4,
                         atten4_pct=(1 - b4 / b0) * 100,
                         atten_min=min(a[0] for a in atts), atten_max=max(a[0] for a in atts),
                         worst_cov=worst[2], p_under_worst=worst[1]))
res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "composition_sensitivity.csv"), index=False)
print(res.round(4).to_string(index=False))
