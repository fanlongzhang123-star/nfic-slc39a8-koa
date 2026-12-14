
import json, pandas as pd
REF = "ra_koa_study/data/references/"
dor = pd.read_csv(REF + "OmniPath_DoRothEA.tsv", sep="\t")
d = set(dor[dor.source_genesymbol=="NFIC"].target_genesymbol)
tr = json.load(open(REF + "TRRUST_Transcription_Factors_2019.json", encoding="utf-8"))
h = set(tr["NFIC human"]); m = set(tr["NFIC mouse"])
print("dor", len(d), "human", len(h), "mouse", len(m))
print("d|h", len(d|h), "d|h|m", len(d|h|m), "m only:", sorted(m - d - h))
