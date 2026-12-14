
import pandas as pd, numpy as np
RES="ra_koa_study/results/"
ccc=pd.read_csv(RES+"scrna/scrna_cell_cell_communication.csv")
cc=ccc[(ccc["Receiver"]=="Damaged_Chondrocyte") & (ccc["Lig_In_CandSet1"])].copy()
print("rows:", len(cc), "unique pairs:", cc.groupby(["Ligand","Receptor"]).ngroups, "senders:", sorted(cc["Sender"].unique()))
mx=cc.groupby(["Ligand","Receptor"])["Comm_Score"].max().sort_values(ascending=False)
print(mx.head(12).to_string())
top=mx.head(9).index.tolist()
sub=cc.set_index(["Ligand","Receptor"]).loc[top].reset_index()
print("\nedges:", len(sub), "senders in top9:", sorted(sub["Sender"].unique()))
ax=pd.read_csv(RES+"stage3/stage3_lr_cartilage_axes.csv")
ax["key"]=list(zip(ax["Ligand_Synovium"],ax["Receptor_Cartilage"]))
m=ax.set_index("key").loc[top]
print("\naxes join cols:", [c for c in m.columns if c in ("Axis_Score","Curation_Effort","Rec_Catabolism_r","Rec_Catabolism_P")])
print(m[["Axis_Score","Curation_Effort","Rec_Catabolism_r","Rec_Catabolism_P"]].round(4).to_string())
