![proStAMP downstream analysis repository structure](docs/proStAMP-downstream-analysis.png)

# proStAMP downstream analysis

Scripts supporting the proStAMP manuscript, including data preparation, pN/pS computation, protein-structure clustering, statistical analysis, and figure generation.

## Repository contents

Paths below are relative to `scripts/`.

| File or folder | Purpose |
| --- | --- |
| `data_preparation/01_plddt_merger.py` | Combine per-species AFDB and ESMatlas average-pLDDT reports into a protein-level confidence table. |
| `data_preparation/02_merge_species_results.py` | Merge per-species SNP structural-feature tables and append binding-pocket and protein–protein interface metadata. |
| `data_preparation/03_summarize_species_batch.py` | Summarize SNP counts and gene-level structural annotation coverage by species. |
| `data_preparation/04_precompute_distributions.py` | Calculate counts, means, and quantiles of structural features by species and variant effect. |
| `pnps_computation/compute_pnps_structural_metrics.py` | Calculate gene-level pN/pS using coding-sequence-derived site counts and summarize structural features of missense and synonymous variants. |
| `data_analysis/` | R Markdown document containing the manuscript analyses, statistical comparisons, and figures. |
| `structure_clustering/easyclust_job.sh` | Cluster protein structures using Foldseek. |
| `structure_clustering/rank_clusters.sh` | Generate protein-to-cluster assignments with cluster IDs ranked by decreasing cluster size. |
| `structure_clustering/purity_analysis.sh` | Align cluster representatives against the structure collection and retain representative–member comparisons. |
| `structure_clustering/cluster_purity.py` | Calculate mean alignment LDDT and TM-score per representative after excluding self-comparisons. |
| `python_data_prep.sh` | SLURM job script for data preparation. |
| `python_pnps.sh` | SLURM job script for pN/pS computation. |

## Software requirements

The Python analyses use:

- Python 3.13.3
- pandas 2.2.3
- NumPy 2.2.5

Create the Python environment with:

```bash
conda create -n python_env -c conda-forge \
  python=3.13.3 pandas=2.2.3 numpy=2.2.5
```

Cluster jobs use Bash, SLURM, and Conda. Structural clustering and alignment require Foldseek, installed in the `foldseek` environment used by the launchers. The R Markdown analysis requires R and the packages loaded in that document.

## Data preparation and pN/pS computation

These scripts use paths relative to the original Snakemake workflow working directory. Inputs include per-species structural annotations, binding-pocket and interface metadata, pLDDT reports, reference gene counts, and coding sequences in FASTA format.

| Input | Main output |
| --- | --- |
| Per-species AFDB and ESMatlas pLDDT reports | `merged_average_pLDDT.tsv` |
| Per-species SNP structural features and pocket/interface metadata | `data/all_species_results/all_species_snv_structural_features.tsv` |
| Per-species SNP structural features and reference gene counts | Per-species `species_summary.csv` files and `all_species_summary.csv` under `data/summaries/` |
| Per-species SNP structural features | `data/summaries/distributions_summary.csv` |
| `data/all_species_results/all_species_snv_structural_features_fixed.tsv` and `data/species_genes_overall/genes.db.fasta` | `data/results_pnps/pnps_species_gene.tsv` |

Set the Conda initialization path, script locations, and input/output paths in the launchers for the local installation.

From the workflow working directory, submit data preparation:

```bash
REPO=/absolute/path/to/proStAMP-downstream-analysis

mkdir -p logs
sbatch "$REPO/scripts/python_data_prep.sh"
```

After preparation finishes and the pN/pS annotation input is available, submit:

```bash
sbatch "$REPO/scripts/python_pnps.sh"
```

The pN/pS annotation input uses the `Impact` column for variant-effect labels. Gene identifiers must match the coding-sequence identifiers extracted from the FASTA headers.

## Protein-structure clustering

Run the clustering scripts from an independent working directory containing the analysed PDB structures directly under `./structures/`. Representative structure filenames follow `<identifier>.pdb`.

The clustering launcher uses these settings:

```bash
STRUCT_DIR="./structures"
OUT_DIR="./results/res/res"
```

`OUT_DIR` is the Foldseek output prefix, producing `./results/res/res_cluster.tsv`.

The representative-alignment launcher uses:

```bash
STRUCT_DIR="./structures"
CLUTSV="./results/res/res_cluster.tsv"
WORK="./results/res"
```

### 1. Cluster structures

From the independent working directory:

```bash
REPO=/absolute/path/to/proStAMP-downstream-analysis

mkdir -p logs results/res
sbatch "$REPO/scripts/structure_clustering/easyclust_job.sh"
```

Clustering uses:

```text
-e 0.01 -c 0.9 --cov-mode 0
```

### 2. Rank clusters and align representatives

After clustering finishes:

```bash
bash "$REPO/scripts/structure_clustering/rank_clusters.sh"

sbatch "$REPO/scripts/structure_clustering/purity_analysis.sh"
```

Representative alignment uses `-e inf -a --max-seqs 60000` and exports `query,target,lddt,alntmscore`. Alignments are then filtered to representative–member pairs present in the clustering output.

### 3. Summarize structural similarity

After the alignment job finishes:

```bash
conda run -n python_env python \
  "$REPO/scripts/structure_clustering/cluster_purity.py"
```

### Clustering outputs

All paths below are relative to the independent working directory.

| File | Contents |
| --- | --- |
| `results/res/res_cluster.tsv` | Foldseek representative–member assignments. |
| `results/res/protein_to_cluster_ranked.tsv` | Protein identifiers, ranked cluster IDs, representative identifiers, and cluster sizes. |
| `results/res/rep_vs_all` | Representative-to-structure alignments with LDDT and TM-score. |
| `results/res/rep_vs_members` | Alignments restricted to assigned cluster members. |
| `results/res/cluster_purity.tsv` | Per-representative counts and mean alignment scores, excluding self-comparisons. |

The manuscript uses `protein_to_cluster_ranked.tsv` and `cluster_purity.tsv`.

In the ranked table, `cluster_size` counts membership rows. In the purity table, it counts recovered non-self alignment rows. Clusters without non-self alignments are absent from the purity table. Join the tables using `rep_protein_id` and `representative`, respectively.

## Manuscript analyses and figures

The R Markdown document in `scripts/data_analysis/` contains the downstream analyses, statistical comparisons, and figure-generation code.

Set its input paths to the local dataset locations and execute its sections in order using the prepared annotation tables, pN/pS results, and clustering outputs.
