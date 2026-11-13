#!/bin/bash
#SBATCH --job-name=pnps_species_gene
#SBATCH --time=4:30:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err


# This is a script to run pN/pS analysis

# ---------------------------
# User config (edit these)
# ---------------------------
# Paths
ANNOTATIONS="data/all_species_results/all_species_snv_structural_features.tsv"   # big merged SNV file
CDS_FASTA="data/species_genes_overall/genes.db.fasta"           # CDS fasta
OUTDIR="data/results_pnps"                                           # output dir

# Script location (adjust if needed)
SCRIPT="scripts/compute_pnps_structural_metrics.py"

# Grouping and performance
GROUPBY="species_gene"          # options: gene,species,species_gene (comma-separated OK)
CHUNKSIZE=2000000               # tune based on RAM
SEP=""                          # leave empty to auto-detect (.tsv/.csv). Set to ',' or '\t' to force.

# FASTA header regex:
HEADER_REGEX='^>(\S+)'


# ---------------------------
# Environment
# ---------------------------
# Conda init
source /scratch/p319019/opt/miniforge3/etc/profile.d/conda.sh
conda activate python_env


# ---------------------------
# Run
# ---------------------------

python "$SCRIPT" \
  --annotations "$ANNOTATIONS" \
  --cds-fasta "$CDS_FASTA" \
  --header-regex "$HEADER_REGEX" \
  --groupby "$GROUPBY" \
  --outdir "$OUTDIR" \
  --chunksize "$CHUNKSIZE" \
  ${SEP:+--sep "$SEP"}

echo "[INFO] Finished: $(date)"

# Deactivate the conda environment
conda deactivate

