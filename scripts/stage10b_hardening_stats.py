"""Stage 10b: composition-adjusted associations, within-cell-type single-cell
contrasts, MR power bounds, protein-level spatial validation and the
affinity-versus-occupancy comparison. Outputs -> results/hardening/
"""
import os, json, math, re
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import urllib.request, ssl

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(RES, "hardening")
os.makedirs(OUT, exist_ok=True)
report = {}

expr = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_expr.csv.gz"), index_col=0)
meta = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_meta.csv")).set_index("GSM")
cib = pd.read_csv(os.path.join(RES, "stage2/GSE89408_cibersort.csv"), index_col=0)
sub = pd.read_csv(os.path.join(RES, "stage2/GSE89408_oa_subtypes.csv")).set_index("GSM")
genes = ["NFIC", "SLC39A8"]

# ---------- 1. composition-adjusted association ----------
rows = []
def adj_contrast(name, idx_case, idx_ctrl):
    for g in genes:
        y = expr.loc[g, list(idx_case) + list(idx_ctrl)].values.astype(float)
        grp = np.r_[np.ones(len(idx_case)), np.zeros(len(idx_ctrl))]
        samples = list(idx_case) + list(idx_ctrl)
        v = expr.loc[g]
        d = (v[idx_case].mean() - v[idx_ctrl].mean()) / np.sqrt(
            ((len(idx_case)-1)*v[idx_case].var() + (len(idx_ctrl)-1)*v[idx_ctrl].var()) /
            (len(idx_case)+len(idx_ctrl)-2))
        X0 = sm.add_constant(grp)
        m0 = sm.OLS(y, X0).fit()
        frac = cib.loc[samples].astype(float).fillna(0.0)
        frac = frac.loc[:, frac.std() > 1e-6]
        X1 = sm.add_constant(np.c_[grp, frac.values])
        m1 = sm.OLS(y, X1).fit()
        b0, p0 = m0.params[1], m0.pvalues[1]
        b1, p1 = m1.params[1], m1.pvalues[1]
        att = (1 - b1 / b0) * 100 if b0 != 0 else np.nan
        rows.append(dict(contrast=name, gene=g, n=len(samples), d_cohen=d,
                         beta_unadj=b0, p_unadj=p0, beta_adj=b1, p_adj=p1,
                         attenuation_pct=att))
adj_contrast("High_Inflam_vs_Low_Inflam_KOA",
             sub[sub.KOA_Subtype == "High_Inflam_RA_like_KOA"].index,
             sub[sub.KOA_Subtype == "Low_Inflam_KOA"].index)
adj_contrast("RA_vs_Normal",
             meta[meta.group == "RA"].index, meta[meta.group == "Normal"].index)
comp = pd.DataFrame(rows)
comp.to_csv(os.path.join(OUT, "composition_adjusted.csv"), index=False)
print(comp.round(4).to_string(index=False))
report["composition"] = comp.round(4).to_dict("records")

# ---------- 2. within-cell-type single-cell contrast ----------
sc = pd.read_csv(os.path.join(RES, "scrna/scrna_umap_and_dpt_cache.csv"), index_col=0)
sc_rows = []
for ct in sorted(sc.cell_type.dropna().unique()):
    sub_ct = sc[sc.cell_type == ct]
    for g in genes + ["S100A9"]:
        if g not in sub_ct:
            continue
        a = sub_ct[sub_ct.disease == "RA"][g].astype(float).values
        b = sub_ct[sub_ct.disease == "KOA"][g].astype(float).values
        if len(a) < 30 or len(b) < 30:
            continue
        u, pu = stats.mannwhitneyu(a, b, alternative="two-sided")
        auc = u / (len(a) * len(b))
        sc_rows.append(dict(cell_type=ct, gene=g, n_RA=len(a), n_KOA=len(b),
                            mean_RA=a.mean(), mean_KOA=b.mean(),
                            log2_diff=math.log2((a.mean()+1e-3)/(b.mean()+1e-3)),
                            auc_RA_vs_KOA=auc, p=pu))
scdf = pd.DataFrame(sc_rows).sort_values(["gene", "p"])
scdf.to_csv(os.path.join(OUT, "scrna_within_celltype.csv"), index=False)
print("\nscRNA within-cell-type (top per gene)")
for g in genes:
    print(scdf[scdf.gene == g].head(6).round(4).to_string(index=False))
report["scrna"] = scdf.round(4).to_dict("records")

# ---------- 3. MR power / exclusion bound ----------
mr = pd.read_csv(os.path.join(RES, "stage4/ra_to_koa_mr_results.csv")).iloc[0]
se = float(mr["ivw_se"]); beta = float(mr["ivw_beta"])
z80 = stats.norm.ppf(0.975) + stats.norm.ppf(0.80)
mr_out = dict(n_snps=int(mr["n_snps"]), or_ivw=float(mr["ivw_or"]),
              l95=float(mr["ivw_or_l95"]), u95=float(mr["ivw_or_u95"]),
              p=float(mr["ivw_p"]), se_ivw=se,
              or_detectable_80pct=float(np.exp(z80 * se)),
              or_excluded_above=float(mr["ivw_or_u95"]))
print("\nMR", mr_out)
report["mr"] = mr_out

# ---------- 4. affinity versus occupancy ----------
vina = pd.read_csv(os.path.join(RES, "docking/slc39a8_vina_screening_results.csv"))
occ = pd.read_csv(os.path.join(RES, "md/analysis/contact_occupancy_statistics.csv"))
occ2 = occ[(occ.threshold == 2)].pivot_table(index="ligand", columns="replica", values="fraction")
occ2["min_replica"] = occ2.min(axis=1)
m = vina[["Name", "Vina_Affinity_kcal", "QED"]].rename(columns={"Name": "ligand"}).merge(
    occ2.reset_index(), left_on="ligand", right_on="ligand", how="inner")
if len(m) >= 4:
    r, p = stats.spearmanr(m["Vina_Affinity_kcal"], m["min_replica"])
    print("\naffinity vs occupancy spearman r=%.3f p=%.3f n=%d" % (r, p, len(m)))
    report["affinity_occupancy"] = dict(r=float(r), p=float(p), n=int(len(m)))
    m.to_csv(os.path.join(OUT, "affinity_vs_occupancy.csv"), index=False)

# ---------- 5. protein-level spatial validation (PXD062696) ----------
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
pid = "PXD062696"
req = urllib.request.Request(f"https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{pid}/files",
                             headers={"User-Agent": "Mozilla/5.0"})
files = json.loads(urllib.request.urlopen(req, timeout=40, context=ctx).read())
u = None
for f in files:
    if f.get("fileName", "").endswith("pg_matrix.tsv"):
        for loc in f.get("publicFileLocations", []):
            v = loc.get("value", "")
            if v.startswith("ftp://"):
                u = "https://ftp.pride.ebi.ac.uk/" + v.split("ftp.pride.ebi.ac.uk/", 1)[1]
raw = urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "Mozilla/5.0"}),
                             timeout=120, context=ctx).read().decode("utf-8", "ignore")
lines = raw.split("\n")
hdr = lines[0].rstrip("\r").split("\t")
names = hdr[5:]
rows = {}
for ln in lines[1:]:
    c = ln.rstrip("\r").split("\t")
    if len(c) > 4:
        rows[c[3]] = c[5:]
panel = ["NFIC", "S100A9", "TFRC", "MMP3", "MMP1", "COL2A1", "ADAMTS5", "SLC39A8", "ZIP8"]
prot_rows = []
for g in panel:
    vals = rows.get(g)
    if vals is None:
        prot_rows.append(dict(gene=g, detected=False, n_quant=0, mean_lining=np.nan,
                              mean_sublining=np.nan, log2_LS=np.nan, t=np.nan, p=np.nan, n_pairs=0))
        continue
    d = {}
    for n, v in zip(names, vals):
        mm = re.search(r"(P\d+)-([LS])", n)
        if not mm:
            continue
        try:
            x = float(v)
        except Exception:
            continue
        if x <= 0:
            continue
        d.setdefault(mm.group(1), {})[mm.group(2)] = math.log2(x)
    pairs = [(v["L"], v["S"]) for v in d.values() if "L" in v and "S" in v]
    diffs = [a - b for a, b in pairs]
    t, p = (stats.ttest_rel([a for a, _ in pairs], [b for _, b in pairs]) if len(pairs) > 2 else (np.nan, np.nan))
    prot_rows.append(dict(gene=g, detected=True, n_quant=sum(1 for v in vals if v not in ("", "NaN")),
                          mean_lining=float(np.mean([a for a, _ in pairs])) if pairs else np.nan,
                          mean_sublining=float(np.mean([b for _, b in pairs])) if pairs else np.nan,
                          log2_LS=float(np.mean(diffs)) if diffs else np.nan,
                          t=float(t) if t == t else np.nan, p=float(p) if p == p else np.nan,
                          n_pairs=len(pairs)))
prot = pd.DataFrame(prot_rows)
prot.to_csv(os.path.join(OUT, "protein_spatial_PXD062696.csv"), index=False)
print("\nprotein spatial")
print(prot.round(4).to_string(index=False))
report["protein"] = prot.round(4).to_dict("records")
report["protein_pairs"] = {g: [[round(a, 3), round(b, 3)] for a, b in
                               [(math.log2(x), math.log2(y)) for x, y in
                                [(float(vv) if vv not in ("", "NaN") else np.nan,)]*0]] for g in []}

json.dump(report, open(os.path.join(OUT, "hardening_report.json"), "w"), indent=1, default=float)
print("\nsaved ->", OUT)
