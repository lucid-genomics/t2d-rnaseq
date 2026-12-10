import glob
import json
import os
import pandas as pd

rows = []
for f in glob.glob("work/*/*/*/lib_format_counts.json"):
    d = json.load(open(f))
    sample = f.split("/")[-2]
    rows.append([sample, d["expected_format"], d["SF"], d["SR"], d["U"], os.path.getmtime(f)])

df = pd.DataFrame(rows, columns=["sample", "call", "SF", "SR", "U", "mtime"])

# keep only the newest result per sample (a -resume rerun leaves the old one in work/)
df = df.sort_values("mtime").drop_duplicates("sample", keep="last").drop(columns="mtime")

df["reverse_share"] = (df.SR / (df.SF + df.SR + df.U)).round(3)
df = df.sort_values("sample")
df.to_csv("strandedness_calls.tsv", sep="\t", index=False)
print(df.to_string(index=False))
