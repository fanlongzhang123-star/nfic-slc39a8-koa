
import json, pandas as pd, numpy as np, gseapy as gp
RES="ra_koa_study/results/"
ccc=pd.read_csv(RES+"scrna/scrna_cell_cell_communication.csv")
print("cols:", list(ccc.columns))
cc=ccc[(ccc["Receiver"]=="Damaged_Chondrocyte") & (ccc["Lig_In_CandSet1"])].sort_values("Comm_Score",ascending=False).head(9)
print(cc[["Sender","Ligand","Receptor","Comm_Score"]].to_string(index=False))
genes=sorted(set(cc["Ligand"])|set(cc["Receptor"]))
print("genes:", len(genes), genes)
go=json.load(open("ra_koa_study/data/references/GO_Biological_Process_2023.json",encoding="utf-8"))
bg=pd.read_csv(RES+"stage1/discovery_gse89408_expr.csv.gz",index_col=0,usecols=[0]).index.tolist()
print("bg:", len(bg))
enr=gp.enrich(gene_list=genes, gene_sets=go, background=bg, outdir=None, verbose=False, no_plot=True)
df=enr.results
df=df.sort_values("P-value").head(12)
print(df[["Term","Overlap","P-value","Adjusted P-value","Odds Ratio","Combined Score"]].to_string(index=False))
