#!/bin/bash
#SBATCH --job-name=foldseek_purity
#SBATCH --time=10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# This is a script to run foldseek easy clust algorithm

# Source the Conda initialization script directly
source /scratch/p319019/opt/miniforge3/etc/profile.d/conda.sh

# Active the appropriate environment
conda activate foldseek

# paths
STRUCT_DIR="./structures"
CLUTSV="./results/res/res_cluster.tsv"
WORK="./results/res"
TMP="./tmp_res"

mkdir -p "$WORK" "$TMP"

# Threads
THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OMP_NUM_THREADS="$THREADS"

echo "===== Foldseek purity run ====="
echo "Date: $(date)"
echo "Threads: $THREADS"
echo "STRUCT_DIR: $STRUCT_DIR"
echo "CLUTSV: $CLUTSV"
echo "WORK: $WORK"
echo "TMP: $TMP"
echo "Foldseek version: $(foldseek version || true)"
echo "PDB count: $(find "$STRUCT_DIR" -maxdepth 2 -type f -name "*.pdb" | wc -l)"
echo "================================"

# -----------------------------
# Sanity checks
# -----------------------------
if [ ! -d "$STRUCT_DIR" ]; then
  echo "ERROR: STRUCT_DIR does not exist: $STRUCT_DIR" >&2
  exit 1
fi

N_PDB=$(find "$STRUCT_DIR" -maxdepth 1 -type f -iname "*.pdb" | wc -l)
echo "Found $N_PDB .pdb files in $STRUCT_DIR"
if [ "$N_PDB" -eq 0 ]; then
  echo "ERROR: No .pdb files found in $STRUCT_DIR" >&2
  exit 1
fi

if [ ! -f "$CLUTSV" ]; then
  echo "ERROR: CLUTSV not found: $CLUTSV" >&2
  exit 1
fi

# --------------------------------------
# 1) Build representative PDB file list (no symlinks)
# --------------------------------------
echo "[1/3] Building representative file list..."
cut -f1 "$CLUTSV" | sort -u > "$WORK/rep_ids.txt"

mkdir -p "$WORK/reps_pdb"

# copy (only if source exists)
awk -v sdir="$STRUCT_DIR" -v rdir="$WORK/reps_pdb" '
  {
    src = sdir "/" $1 ".pdb";
    dst = rdir "/" $1 ".pdb";
    print "if [ -f \"" src "\" ]; then cp -f \"" src "\" \"" dst "\"; fi"
  }
' "$WORK/rep_ids.txt" | bash

# -----------------------------
# 2) easy-search reps vs all, export lddt + alntmscore
#    IMPORTANT: --max-seqs must exceed max cluster size; using 60000
# -----------------------------
echo "[2/3] Running foldseek easy-search (rep vs all)..."
foldseek easy-search "${WORK}/reps_pdb" "$STRUCT_DIR" "${WORK}/rep_vs_all" "$TMP" \
  -e inf -a \
  --max-seqs 60000 \
  --threads "$THREADS" \
  --format-output "query,target,lddt,alntmscore"

# -----------------------------
# 3) Filter to cluster member pairs only (rep->member from clustering)
# -----------------------------
echo "[3/3] Filtering to clustering rep->member pairs..."
# Note: rep_vs_all.tsv has no header; it's exactly 4 columns due to --format-output
awk -F'\t' '
  NR==FNR { ok[$1 FS $2]=1; next }
  (($1 FS $2) in ok) { print }
' "$CLUTSV" "${WORK}/rep_vs_all" > "${WORK}/rep_vs_members"

# -----------------------------
# Final summary
# -----------------------------
echo "Assignments in CLUTSV: $(wc -l < "$CLUTSV")"
echo "Alignments kept: $(wc -l < "${WORK}/rep_vs_members")"
echo "Output: ${WORK}/rep_vs_members"
echo "Next step: run cluster_purity.py to generate cluster_purity.tsv"
echo "Finished: $(date)"

