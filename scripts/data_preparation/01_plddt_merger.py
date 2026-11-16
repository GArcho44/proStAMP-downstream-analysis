from pathlib import Path
import pandas as pd

def collect_plddt_reports(base_reports_dir, output_file):
    base_reports_dir = Path(base_reports_dir)
    all_rows = []

    print(f"Looking under: {base_reports_dir.resolve()}")

    # each subfolder is a species code
    for species_dir in base_reports_dir.iterdir():
        if not species_dir.is_dir():
            continue

        species = species_dir.name

        afdb_file = species_dir / "afdb_report" / "pLDDT_scores.tsv"
        esm_file  = species_dir / "esm_report"  / "pLDDT_scores.tsv"

        # AFDB
        if afdb_file.exists():
            try:
                df = pd.read_csv(afdb_file, sep="\t")
                if not df.empty:
                    df = df[["UniProt_ID", "Average_pLDDT"]].drop_duplicates()
                    df = df.rename(columns={
                        "UniProt_ID": "protein_id",
                        "Average_pLDDT": "average_pLDDT"
                    })
                    df["method"] = "AFDB"
                    df["species"] = species
                    all_rows.append(df)
            except Exception as e:
                print(f"Skipping AFDB file {afdb_file}: {e}")

        # ESMatlas
        if esm_file.exists():
            try:
                df = pd.read_csv(esm_file, sep="\t")
                if not df.empty:
                    df = df[["MGYP_ID", "Average_pLDDT"]].drop_duplicates()
                    df = df.rename(columns={
                        "MGYP_ID": "protein_id",
                        "Average_pLDDT": "average_pLDDT"
                    })
                    df["average_pLDDT"] = pd.to_numeric(df["average_pLDDT"], errors="coerce") * 100
                    df["method"] = "ESMatlas"
                    df["species"] = species
                    all_rows.append(df)
            except Exception as e:
                print(f"Skipping ESMatlas file {esm_file}: {e}")

    if not all_rows:
        print("No usable report tables found.")
        return

    merged_df = pd.concat(all_rows, ignore_index=True)
    merged_df = merged_df[["protein_id", "method", "species", "average_pLDDT"]]
    merged_df = merged_df.dropna(subset=["protein_id", "average_pLDDT"])
    merged_df["average_pLDDT"] = merged_df["average_pLDDT"].round(2)

    output_file = Path(output_file)
    output_file.parent.mkdir(parents=True, exist_ok=True)
    merged_df.to_csv(output_file, sep="\t", index=False)

    print(f"Saved merged table to: {output_file.resolve()}")
    print(f"Total proteins saved: {len(merged_df)}")


if __name__ == "__main__":
    base_reports_dir = "../data/reports"
    output_file = "../data/reports/merged_average_pLDDT.tsv"
    collect_plddt_reports(base_reports_dir, output_file)
