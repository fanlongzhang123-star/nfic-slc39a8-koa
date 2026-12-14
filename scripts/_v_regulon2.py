
import json, pandas as pd, numpy as np
REF = "ra_koa_study/data/references/"
R = "ra_koa_study/results/"
dor = pd.read_csv(REF + "OmniPath_DoRothEA.tsv", sep="\t")
dor["sign"] = np.where(dor["is_inhibition"] == 1, -1.0, 1.0)
tf_regs = {}
for tf, grp in dor.groupby("source_genesymbol"):
    t = grp.groupby("target_genesymbol")["sign"].mean().to_dict()
    if len(t) >= 10:
        tf_regs[tf] = t
tr = json.load(open(REF + "TRRUST_Transcription_Factors_2019.json", encoding="utf-8"))
trsets = {}
for k, v in tr.items():
    if k.endswith(" human"):
        trsets.setdefault(k.split(" ")[0], set()).update(v)
cand = pd.read_csv(R + "stage3/candidate_set_1.csv", index_col=0)
cand_genes = set(cand.index)
dor_t = set(tf_regs["NFIC"].keys())
trr_t = trsets.get("NFIC", set())
print("NFIC DoRothEA targets:", len(dor_t), " TRRUST targets:", len(trr_t))
print("union:", len(dor_t | trr_t), "intersect:", len(dor_t & trr_t))
for bgname, bg in [("cand+expr?", None)]:
    pass
# background: use union of gene universe from stage3 master tf table? try expression index
expr = pd.read_csv(R + "stage1/discovery_gse89408_expr.csv.gz", index_col=0)
bg = set(expr.index)
print("bg genes (GSE89408 expr):", len(bg))
u = (dor_t | trr_t) & bg
print("union ∩ bg:", len(u))
hits = sorted(cand_genes & (dor_t | trr_t))
print("cand hits (no bg):", len(hits), hits)
hits_bg = sorted(cand_genes & u)
print("cand hits (bg):", len(hits_bg), hits_bg)
for g in ["MATN1","COL1A1","COL18A1","ITGA5","KLF4","PDGFRA","CCL2"]:
    print(g, "in regulon:", g in (dor_t|trr_t), "in bg:", g in bg, "dor:", g in dor_t, "trrust:", g in trr_t)
