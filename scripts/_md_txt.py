
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx, pandas as pd
d = docx.Document("manuscript_polished_EN_v11.docx")
for i in [51,54,102,103,104,105,106,107,108]:
    print(f"\n[{i}] {d.paragraphs[i].text[:1100]}")
print("\n=== ligand_retention_summary ===")
print(pd.read_csv("results/md/analysis/ligand_retention_summary.csv").to_string(index=False))
