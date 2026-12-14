
import json, pandas as pd, numpy as np
REF = "ra_koa_study/data/references/"
dor = pd.read_csv(REF + "OmniPath_DoRothEA.tsv", sep="\t")
n = dor[dor.source_genesymbol == "NFIC"]
print("DoRothEA NFIC rows:", len(n), "unique targets:", n.target_genesymbol.nunique())
for g in ["KLF4","PDGFRA","MATN1","COL1A1","COL18A1","ITGA5","CCL2"]:
    print("  dor has", g, ":", g in set(n.target_genesymbol))
tr = json.load(open(REF + "TRRUST_Transcription_Factors_2019.json", encoding="utf-8"))
for k in tr:
    if k.startswith("NFIC"):
        v = tr[k]
        print("TRRUST key:", k, "n targets:", len(v))
        for g in ["KLF4","PDGFRA","MATN1","COL1A1","COL18A1","ITGA5","CCL2"]:
            print("   trrust has", g, ":", g in set(v))
chea = json.load(open(REF + "ChEA_2022.json", encoding="utf-8"))
for k in chea:
    if "NFIC" in k:
        print("ChEA key:", k, "n:", len(chea[k]))
        for g in ["KLF4","PDGFRA"]:
            print("   chea has", g, ":", g in set(chea[k]))
        break
