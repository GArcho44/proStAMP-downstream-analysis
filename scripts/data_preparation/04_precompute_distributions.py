import os, glob, argparse
import pandas as pd

def parse_args():
    ap = argparse.ArgumentParser()
    ap.add_argument("--merged_root", default="data/merged_features")
    ap.add_argument("--out_csv", default="data/summaries/distributions_summary.csv")
    return ap.parse_args()

def main():
    args = parse_args()
    rows = []
    paths = sorted(glob.glob(os.path.join(args.merged_root, "*", "snv_structural_features_merged.tsv")))
    for p in paths:
        species = os.path.basename(os.path.dirname(p))
        df = pd.read_csv(p, sep="\t", low_memory=False)

        # NEW: drop first row (bug)
        if len(df) > 0:
            df = df.iloc[1:, :].copy()

        # NEW: keep only rows for this species via gene_code prefix
        if "gene_code" in df.columns:
            before = len(df)
            df = df[df["gene_code"].astype(str).str.startswith(f"{species}_")]
            dropped = before - len(df)
            if dropped > 0:
                print(f"[INFO] {species}: dropped {dropped} stray rows not matching '{species}_'")
        else:
            print(f"[WARN] {species}: 'gene_code' not found; skipping species.")
            continue

        # effect extraction
        if "ann_field" in df.columns:
            eff = df["ann_field"].astype(str)
        else:
            eff = None
            for col in df.columns:
                s = df[col].astype(str)
                if s.str.contains("ANN=").any():
                    eff = s; break
        if eff is not None:
            df["_effect"] = eff.str.extract(r"ANN=[^|]*\|([^|]+)\|", expand=False)
        else:
            df["_effect"] = None

        for feat in ["rsa","DTL","DTPPI"]:
            if feat not in df.columns: 
                continue
            sub = df[[feat, "_effect"]].dropna()
            if sub.empty: 
                continue
            grp = sub.groupby("_effect")[feat].quantile([0.1,0.25,0.5,0.75,0.9]).unstack()
            mean = sub.groupby("_effect")[feat].mean()
            for eff_name in grp.index:
                rows.append({
                    "species": species,
                    "feature": feat,
                    "effect": eff_name,
                    "n": int((sub["_effect"]==eff_name).sum()),
                    "mean": mean.get(eff_name, float("nan")),
                    "q10": grp.loc[eff_name, 0.1],
                    "q25": grp.loc[eff_name, 0.25],
                    "q50": grp.loc[eff_name, 0.5],
                    "q75": grp.loc[eff_name, 0.75],
                    "q90": grp.loc[eff_name, 0.9],
                })
    os.makedirs(os.path.dirname(args.out_csv), exist_ok=True)
    pd.DataFrame(rows).to_csv(args.out_csv, index=False)
    print(f"[INFO] wrote {args.out_csv}")

if __name__ == "__main__":
    main()

