#!/usr/bin/env bash
# Merge kallisto est_counts (column 4) into one transcript-level matrix
set -euo pipefail
mkdir -p results
tmp=$(mktemp -d)
dirs=(quant/*_kallisto_out)

{ echo target_id; tail -n +2 "${dirs[0]}/abundance.tsv" | cut -f1; } > "$tmp/000_ids"
for d in "${dirs[@]}"; do
    sample=$(basename "$d" _kallisto_out)
    { echo "$sample"; tail -n +2 "$d/abundance.tsv" | cut -f4; } > "$tmp/$sample"
done
paste "$tmp"/* > results/transcript_counts_matrix.tsv
rm -r "$tmp"
