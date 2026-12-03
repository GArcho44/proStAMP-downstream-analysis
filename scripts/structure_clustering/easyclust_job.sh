#!/bin/bash
#SBATCH --job-name=foldseek_clust
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=180G
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# This is a script to run foldseek easy clust algorithm

# Source the Conda initialization script directly
source /scratch/p319019/opt/miniforge3/etc/profile.d/conda.sh

# Active the appropriate environment
conda activate foldseek

# Paths
STRUCT_DIR="./structures"
OUT_DIR="./results/res"
TMP_DIR="./tmp_${SLURM_JOB_ID}"

# Run clustering with paper-like thresholds
foldseek easy-cluster "$STRUCT_DIR" "$OUT_DIR" "$TMP_DIR" \
  --threads "${SLURM_CPUS_PER_TASK}" \
  -e 0.01 \
  -c 0.9 --cov-mode 0

# -- End -- #

