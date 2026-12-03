#!/usr/bin/env python3

import pandas as pd

# --------------------------------------------------
# Define input/output here
# --------------------------------------------------
INPUT_FILE = "./results/res/rep_vs_members"
OUTPUT_FILE = "./results/res/cluster_purity.tsv"

# --------------------------------------------------
# Read rep_vs_members
# Expected tab-separated columns:
# 0 = representative
# 1 = member
# 2 = lddt
# 3 = alntmscore
# --------------------------------------------------
df = pd.read_csv(INPUT_FILE, sep="\t", header=None)

df = df.iloc[:, [0, 1, 2, 3]].copy()
df.columns = ["representative", "member", "lddt", "alntmscore"]

# Exclude self-comparisons
df = df[df["representative"] != df["member"]].copy()

# Make sure numeric columns are numeric
df["lddt"] = pd.to_numeric(df["lddt"], errors="coerce")
df["alntmscore"] = pd.to_numeric(df["alntmscore"], errors="coerce")

# Aggregate per representative
out = (
    df.groupby("representative", as_index=False)
      .agg(
          cluster_size=("member", "size"),
          mean_lddt=("lddt", "mean"),
          mean_alntmscore=("alntmscore", "mean")
      )
      .sort_values("cluster_size", ascending=False)
)

# Save output
out.to_csv(OUTPUT_FILE, sep="\t", index=False)

print(f"Done. Saved: {OUTPUT_FILE}")
