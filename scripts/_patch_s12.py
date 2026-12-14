p = "stage10e_supp_figures.py"
s = open(p, encoding="utf-8").read()
old = '            v = np.array(json.load(open(os.path.join(HARD, "null_calibration.json")))["label_perm"][k].get("values", []))'
new = '            perm_store = np.load(os.path.join(HARD, "label_perm_auc.npy"), allow_pickle=True).item()\n            v = np.array(perm_store[k])'
assert old in s
s = s.replace(old, new)
open(p, "w", encoding="utf-8").write(s)
print("patched s12")
