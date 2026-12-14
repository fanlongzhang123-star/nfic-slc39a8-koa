
import pandas as pd
tf = pd.read_csv("ra_koa_study/results/stage3/stage3_master_tf_regulons.csv")
c = tf[tf.Concordant_Master_TF == True].copy().sort_values("TF_Priority_Score", ascending=False)
print(c[["TF","TF_Priority_Score","Expressed_in_Synovium","Cand_Hits","Target_Enrich_P","Regulon_Size","Corr_Immune"]].to_string(index=False))
print("\nTop 8 by score (all TFs):")
print(tf.sort_values("TF_Priority_Score", ascending=False).head(8)[["TF","TF_Priority_Score","Concordant_Master_TF","Expressed_in_Synovium"]].to_string(index=False))
