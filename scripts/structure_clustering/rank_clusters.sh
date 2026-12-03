#!/bin/bash
# Run from the independent Foldseek working directory.
# Generate size-ranked protein-to-cluster assignments.

set -euo pipefail

in="./results/res/res_cluster.tsv"
out="./results/res/protein_to_cluster_ranked.tsv"

awk -F'\t' '
  # First pass: count membership rows per representative
  NR==FNR {
    sz[$1]++
    next
  }

  # Second pass: member, representative, cluster size
  {
    print $2 "\t" $1 "\t" sz[$1]
  }
' "$in" "$in" \
| sort -t $'\t' -k3,3nr -k2,2 -k1,1 \
| awk -F'\t' -v OFS='\t' '
  BEGIN {
    print "protein_id", "cluster_id", "rep_protein_id", "cluster_size"
  }
  {
    member = $1
    rep = $2
    size = $3

    if (!(rep in rank)) {
      rank[rep] = ++n
    }

    cid = "cluster_" rank[rep]
    print member, cid, rep, size
  }
' > "$out"
