"""
Merge per-species SNV structural feature TSVs into a single file, and enrich each row
with pocket (DTL) and interface (DTPPI) metadata for the (protein_id, residue_id).

- Writes header once (normalized column names).
- Includes the first file's first data line; skips that exact line in later files.
- Appends DTL/DTPPI descriptive fields without duplicating numeric DTL/DTPPI already present.
- Streams line-by-line -> memory efficient for >10M rows.

Run:
  python scripts/merge_species_results.py \
    --root data/merged_features \
    --out  data/all_species_results/all_species_snv_structural_features.tsv \
    --warn-header-mismatch
"""

import argparse
import csv
import glob
import os
import sys

DTL_EXTRA_COLS = [
    "name", "rank", "score", "probability", "sas_points", "surf_atoms",
    "center_x", "center_y", "center_z", "residue_ids", "surf_atom_ids",
]
DTPPI_EXTRA_COLS = [
    "cluster_id", "num_residues", "avg_confidence", "avg_pLDDT", "residues",
]

# These must exist in per-species TSVs; we don't rename them.
REQUIRED_COL_SUBJECT = "subject_id"   # protein id used for lookup
REQUIRED_COL_RESNUM  = "residue_num"  # residue number used for lookup

def iter_species_tsvs(root):
    pattern = os.path.join(root, "*", "snv_structural_features_merged.tsv")
    return sorted(glob.glob(pattern))

def species_code_from_path(tsv_path):
    return os.path.basename(os.path.dirname(tsv_path))

def load_needed_pairs(tsv_path, subj_idx, res_idx):
    needed = set()
    with open(tsv_path, "r", encoding="utf-8", newline="") as fh:
        _ = fh.readline()  # header
        for line in fh:
            raw = line.rstrip("\n")
            if not raw.strip():
                continue
            parts = raw.split("\t")
            if subj_idx >= len(parts) or res_idx >= len(parts):
                continue
            pid = parts[subj_idx]
            resid = parts[res_idx]
            if pid and resid:
                needed.add((pid, resid))
    return needed

def load_dtl_subset(csv_path, needed_pairs):
    out = {}
    if not os.path.exists(csv_path):
        return out
    with open(csv_path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            pid = (row.get("protein_id") or "").strip()
            resid = str(row.get("residue_id") or "").strip()
            key = (pid, resid)
            if key in needed_pairs and key not in out:
                out[key] = {k: (row.get(k, "") or "").strip() for k in DTL_EXTRA_COLS}
    return out

def load_dtppi_subset(csv_path, needed_pairs):
    out = {}
    if not os.path.exists(csv_path):
        return out
    with open(csv_path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            pid = (row.get("protein_id") or "").strip()
            resid = str(row.get("residue_id") or "").strip()
            key = (pid, resid)
            if key in needed_pairs and key not in out:
                out[key] = {k: (row.get(k, "") or "").strip() for k in DTPPI_EXTRA_COLS}
    return out

def normalize_header_cols(header_cols):
    """
    Rename protein_id* columns in the header only:
      - protein_id_x -> protein_id
      - protein_id_y -> protein_id_with_pocket
      - (plain) protein_id -> protein_id_with_interface, but only if protein_id_x is present
    Returns a new list of column names and a string form (tab-joined).
    """
    new_cols = list(header_cols)

    # Record positions before changing names
    idx_x = new_cols.index("protein_id_x") if "protein_id_x" in new_cols else None
    idx_y = new_cols.index("protein_id_y") if "protein_id_y" in new_cols else None
    idx_plain_list = [i for i, c in enumerate(new_cols) if c == "protein_id"]

    # Rename _x and _y first
    if idx_x is not None:
        new_cols[idx_x] = "protein_id"
    if idx_y is not None:
        new_cols[idx_y] = "protein_id_with_pocket"

    # If there was also a plain protein_id *in addition to* _x, treat the plain as interface
    if idx_x is not None and idx_plain_list:
        # Choose the first plain occurrence (there should typically be exactly one)
        for i in idx_plain_list:
            # Ensure we don't hit the one we just set to "protein_id" (that's idx_x)
            if i != idx_x:
                new_cols[i] = "protein_id_with_interface"
                break

    return new_cols, "\t".join(new_cols)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="data/merged_features",
                    help="Root with {species}/snv_structural_features_merged.tsv")
    ap.add_argument("--out", default="all_species_snv_structural_features.tsv",
                    help="Output TSV")
    ap.add_argument("--dtl-root", default="data/dtl",
                    help="Root for DTL CSVs")
    ap.add_argument("--dtppi-root", default="data/dtppi",
                    help="Root for DTPPI CSVs")
    ap.add_argument("--warn-header-mismatch", action="store_true",
                    help="Warn if normalized headers differ across species")
    args = ap.parse_args()

    tsv_paths = iter_species_tsvs(args.root)
    if not tsv_paths:
        print(f"[ERROR] No TSVs found under {args.root}/{{species}}/snv_structural_features_merged.tsv", file=sys.stderr)
        sys.exit(1)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)

    appended_header = [f"DTL_{c}" for c in DTL_EXTRA_COLS] + [f"DTPPI_{c}" for c in DTPPI_EXTRA_COLS]

    header_written = False
    canonical_header = None
    first_data_line = None
    total_written = total_skipped_dupe = total_skipped_blank = 0

    with open(args.out, "w", encoding="utf-8", newline="") as outfh:
        for idx, species_tsv in enumerate(tsv_paths):
            species = species_code_from_path(species_tsv)

            # ----- Read & normalize header -----
            with open(species_tsv, "r", encoding="utf-8", newline="") as infh:
                header_line = infh.readline()
                if not header_line:
                    print(f"[WARN] Empty file (no header): {species_tsv}")
                    continue

                header_cols = header_line.rstrip("\n").split("\t")
                norm_cols, norm_header_str = normalize_header_cols(header_cols)

                # Resolve indices AFTER normalization (names of subject/resnum unchanged)
                try:
                    subj_idx = norm_cols.index(REQUIRED_COL_SUBJECT)
                    res_idx  = norm_cols.index(REQUIRED_COL_RESNUM)
                except ValueError:
                    print(f"[ERROR] Required columns '{REQUIRED_COL_SUBJECT}' and '{REQUIRED_COL_RESNUM}' "
                          f"not found in {species_tsv}", file=sys.stderr)
                    sys.exit(2)

                if not header_written:
                    canonical_header = norm_header_str
                    outfh.write(canonical_header + "\t" + "\t".join(appended_header) + "\n")
                    header_written = True
                else:
                    if args.warn_header_mismatch and norm_header_str != canonical_header:
                        print(f"[WARN] Header mismatch after normalization in {species_tsv}", file=sys.stderr)

            # ----- First pass: collect needed (protein,residue) -----
            needed_pairs = load_needed_pairs(species_tsv, subj_idx, res_idx)

            # ----- Load per-species DTL/DTPPI subsets -----
            dtl_csv   = os.path.join(args.dtl_root, species, f"{species}_fpocket_dtl_combined.csv")
            dtppi_csv = os.path.join(args.dtppi_root, species, f"{species}_pesto_dtppi_combined.csv")
            dtl_map   = load_dtl_subset(dtl_csv, needed_pairs)
            dtppi_map = load_dtppi_subset(dtppi_csv, needed_pairs)

            # ----- Second pass: stream rows, apply duplicate-first-line rule, append extras -----
            written_this = skipped_dupe_this = skipped_blank_this = 0
            with open(species_tsv, "r", encoding="utf-8", newline="") as infh:
                _ = infh.readline()  # skip original header
                for line in infh:
                    raw = line.rstrip("\n")
                    if not raw.strip():
                        skipped_blank_this += 1
                        continue

                    if idx == 0 and first_data_line is None:
                        first_data_line = raw  # include it for first file
                    elif idx > 0 and first_data_line is not None and raw == first_data_line:
                        skipped_dupe_this += 1
                        continue

                    parts = raw.split("\t")
                    protein_id = parts[subj_idx] if subj_idx < len(parts) else ""
                    residue_id = parts[res_idx] if res_idx < len(parts) else ""
                    key = (protein_id, residue_id)

                    dtl_vals   = [dtl_map.get(key, {}).get(c, "") for c in DTL_EXTRA_COLS]
                    dtppi_vals = [dtppi_map.get(key, {}).get(c, "") for c in DTPPI_EXTRA_COLS]

                    outfh.write(raw + "\t" + "\t".join(dtl_vals + dtppi_vals) + "\n")
                    written_this += 1

            total_written += written_this
            total_skipped_dupe += skipped_dupe_this
            total_skipped_blank += skipped_blank_this

            print(f"[INFO] {os.path.relpath(species_tsv)} ({species}) -> wrote {written_this}, "
                  f"skipped_dupe={skipped_dupe_this}, skipped_blank={skipped_blank_this}")

    print(f"[DONE] Merged into: {args.out}")
    print(f"[STATS] Total written rows: {total_written}")
    print(f"[STATS] Skipped duplicated first-SNV rows (subsequent files): {total_skipped_dupe}")
    print(f"[STATS] Skipped blank rows: {total_skipped_blank}")
    print("[STATS] Appended columns:", ", ".join([f"DTL_{c}" for c in DTL_EXTRA_COLS] + [f"DTPPI_{c}" for c in DTPPI_EXTRA_COLS]))

if __name__ == "__main__":
    main()

