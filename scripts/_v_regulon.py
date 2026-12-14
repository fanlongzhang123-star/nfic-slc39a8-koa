
import pandas as pd, numpy as np
R = "ra_koa_study/results/"
tf = pd.read_csv(R + "stage3/stage3_master_tf_regulons.csv")
print("TF table cols:", list(tf.columns))
nfic = tf[tf.apply(lambda r: "NFIC" in str(r.values), axis=1)]
print(nfic.to_string(index=False)[:2500])
