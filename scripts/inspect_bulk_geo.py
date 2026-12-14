import gzip
import os
import pandas as pd
import numpy as np

data_dir = r"d:\Antigravity-------01\ra_koa_study\data"

def parse_series_matrix(path):
    meta = {}
    sample_ids = []
    char_rows = []
    expr_lines = []
    in_table = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("!Sample_title"):
                meta["title"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                sample_ids = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                meta["source"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip('"') for x in line.split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
            elif line.startswith("!series_matrix_table_end"):
                in_table = False
            elif in_table:
                expr_lines.append(line)
    meta_df = pd.DataFrame({"GSM": sample_ids})
    for k, v in meta.items():
        if len(v) == len(sample_ids):
            meta_df[k] = v
    for i, row in enumerate(char_rows):
        if len(row) == len(sample_ids):
            meta_df[f"char_{i}"] = row
    expr_df = None
    if len(expr_lines) > 1:
        header = [x.strip('"') for x in expr_lines[0].split("\t")]
        rows = [l.split("\t") for l in expr_lines[1:]]
        expr_df = pd.DataFrame(rows, columns=header)
        expr_df.iloc[:, 0] = expr_df.iloc[:, 0].str.strip('"')
        expr_df = expr_df.set_index(header[0])
        expr_df = expr_df.apply(pd.to_numeric, errors="coerce")
    return meta_df, expr_df

files = [
    "GSE55235_series_matrix.txt.gz",
    "GSE55457_series_matrix.txt.gz",
    "GSE89408_series_matrix.txt.gz",
    "GSE77298_series_matrix.txt.gz",
    "GSE82107_series_matrix.txt.gz",
    "GSE114007-GPL11154_series_matrix.txt.gz",
    "GSE114007-GPL18573_series_matrix.txt.gz",
]

for fn in files:
    p = os.path.join(data_dir, fn)
    meta, expr = parse_series_matrix(p)
    print(f"\n=== {fn} ===")
    print(f"Samples: {len(meta)}, Expr shape: {None if expr is None else expr.shape}")
    print(meta.head(5).to_string())
    # Show unique values of characteristics/source/title patterns
    for col in meta.columns:
        if col != "GSM":
            uniq = meta[col].unique()
            print(f"  {col} ({len(uniq)} unique): {uniq[:8]}")
    if expr is not None:
        vals = expr.values.flatten()
        vals = vals[~np.isnan(vals)]
        print(f"  Expr stats: min={vals.min():.3f}, p50={np.median(vals):.3f}, p99={np.percentile(vals,99):.3f}, max={vals.max():.3f}")

# Also inspect GSE89408 count matrix and GSE114007_raw_counts.xlsx
print("\n=== GSE89408_GEO_count_matrix_rename.txt.gz ===")
with gzip.open(os.path.join(data_dir, "GSE89408_GEO_count_matrix_rename.txt.gz"), "rt", encoding="utf-8", errors="replace") as f:
    for i in range(5):
        print(" ", f.readline().rstrip()[:200])

print("\n=== GSE114007_raw_counts.xlsx ===")
xl = pd.ExcelFile(os.path.join(data_dir, "GSE114007_raw_counts.xlsx"))
print("Sheets:", xl.sheet_names)
df_xl = xl.parse(xl.sheet_names[0], nrows=5)
print(df_xl.iloc[:, :8].to_string())
