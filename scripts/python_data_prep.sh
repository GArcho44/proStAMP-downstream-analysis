#!/bin/bash
#SBATCH --job-name=snakemake
#SBATCH --time=2:30:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G

# Source the Conda initialization script directly
source /scratch/p319019/opt/miniforge3/etc/profile.d/conda.sh

# Active the appropriate environment
conda activate python_env

# Run python scripts for:

# merging the plddt scores
python scripts/01_plddt_merger.py

# merging all species information/results into a single .tsv file
python scripts/02_merge_species_results.py \
 --root data/merged_features \
 --out data/all_species_results/all_species_snv_structural_features.tsv \
 --warn-header-mismatch

# summarizing species-level coverage information
python scripts/03_summarize_species_batch.py \
  --merged_root data/merged_features \
  --gene_counts data/species_genes_overall/code_counts.tsv \
  --outdir data/summaries

# computing species-level missense vs. synonymous comparisons
python scripts/04_precompute_distributions.py \
  --merged_root data/merged_features \
  --out_csv data/summaries/distributions_summary.csv

# Deactivate the conda environment
conda deactivate
