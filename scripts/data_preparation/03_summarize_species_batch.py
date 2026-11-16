import os, glob, argparse
import pandas as pd

def parse_args():
    ap = argparse.ArgumentParser(description="Summarize per-species coverage outside pipeline.")
    ap.add_argument("--merged_root", default="data/merged_features",
                    help="Root with per-species merged TSVs (data/merged_features/<species>/snv_structural_features_merged.tsv)")
    ap.add_argument("--gene_counts", default="data/species_genes_overall/code_counts.tsv",
                    help="TSV with: species<TAB>total_genes")
    ap.add_argument("--outdir", default="data/summaries",
                    help="Where to write summaries")
    return ap.parse_args()

def get_ann_series(df):
    if "ann_field" in df.columns:
        return df["ann_field"].astype(str)
    for col in df.columns:
        s = df[col].astype(str)
        if s.str.contains("ANN=").any():
            return s
    return pd.Series([""], index=df.index)

def parse_effect(s):
    if "ANN=" not in s:
        return None
    try:
        payload = s.split("ANN=", 1)[1]
        first = payload.split(",", 1)[0]
        parts = first.split("|")
        return parts[1] if len(parts) > 1 else None
    except Exception:
        return None

def summarize_species(merged_path, total_genes, out_csv):
    species = os.path.basename(os.path.dirname(merged_path))
    df = pd.read_csv(merged_path, sep="\t", low_memory=False)

    # NEW: drop the first line (buggy carry-over row) if present
    if len(df) > 0:
        df = df.iloc[1:, :].copy()

    # Expect 'gene_code' column
    if "gene_code" not in df.columns:
        raise RuntimeError(f"'gene_code' column not found in {merged_path}")

    # NEW: keep only rows matching this species (gene_code prefix "<species>_")
    before = len(df)
    df = df[df["gene_code"].astype(str).str.startswith(f"{species}_")]
    dropped = before - len(df)
    if dropped > 0:
        print(f"[INFO] {species}: dropped {dropped} stray rows not matching '{species}_'")

    ann = get_ann_series(df)
    df["_effect"] = ann.map(parse_effect)

    genes_with_snvs = df["gene_code"].nunique()
    genes_with_structure = df.loc[df["rsa"].notna(), "gene_code"].nunique()
    genes_with_pocket    = df.loc[df["DTL"].notna(), "gene_code"].nunique()
    genes_with_interface = df.loc[df["DTPPI"].notna(), "gene_code"].nunique()
    genes_with_either    = df.loc[(df["DTL"].notna() | df["DTPPI"].notna()), "gene_code"].nunique()
    genes_with_both      = df.loc[(df["DTL"].notna() & df["DTPPI"].notna()), "gene_code"].nunique()

    proteins_with_structure = df.loc[df["rsa"].notna(), "subject_id"].dropna().nunique()

    snvs_total      = len(df)
    snvs_missense   = int((df["_effect"] == "missense_variant").sum())
    snvs_synonymous = int((df["_effect"] == "synonymous_variant").sum())

    pct_genes_with_snvs = (genes_with_snvs / total_genes * 100) if total_genes else 0.0
    def pct_of_snv(x): return (x / genes_with_snvs * 100) if genes_with_snvs else 0.0

    rec = {
        "species": species,
        "total_genes": int(total_genes),
        "genes_with_snvs": int(genes_with_snvs),
        "pct_genes_with_snvs": round(pct_genes_with_snvs, 2),
        "genes_with_structure": int(genes_with_structure),
        "pct_genes_with_structure_of_snv_genes": round(pct_of_snv(genes_with_structure), 2),
        "proteins_with_structure": int(proteins_with_structure),
        "genes_with_pocket": int(genes_with_pocket),
        "pct_genes_with_pocket_of_snv_genes": round(pct_of_snv(genes_with_pocket), 2),
        "genes_with_interface": int(genes_with_interface),
        "pct_genes_with_interface_of_snv_genes": round(pct_of_snv(genes_with_interface), 2),
        "genes_with_either": int(genes_with_either),
        "pct_genes_with_either_of_snv_genes": round(pct_of_snv(genes_with_either), 2),
        "genes_with_both": int(genes_with_both),
        "pct_genes_with_both_of_snv_genes": round(pct_of_snv(genes_with_both), 2),
        "snvs_total": int(snvs_total),
        "snvs_missense": int(snvs_missense),
        "snvs_synonymous": int(snvs_synonymous),
    }
    os.makedirs(os.path.dirname(out_csv), exist_ok=True)
    pd.DataFrame([rec]).to_csv(out_csv, index=False)
    return rec

def main():
    args = parse_args()
    gc = pd.read_csv(args.gene_counts, sep="\t")
    gc_idx = {str(int(s)): int(g) for s, g in zip(gc["Code"], gc["UniqueCount"])}

    merged_paths = sorted(glob.glob(os.path.join(args.merged_root, "*", "snv_structural_features_merged.tsv")))
    all_rows = []
    for mp in merged_paths:
        species = os.path.basename(os.path.dirname(mp))
        if species not in gc_idx:
            print(f"[WARN] species {Code} not found in gene_counts; skipping.")
            continue
        out_csv = os.path.join(args.outdir, species, "species_summary.csv")
        rec = summarize_species(mp, gc_idx[species], out_csv)
        all_rows.append(rec)

    if all_rows:
        out_all = os.path.join(args.outdir, "all_species_summary.csv")
        pd.DataFrame(all_rows).to_csv(out_all, index=False)
        print(f"[INFO] Wrote {len(all_rows)} species summaries and {out_all}")
    else:
        print("[INFO] No summaries written; check paths.")

if __name__ == "__main__":
    main()

