#!/usr/bin/env bash
# Transcript quantification with kallisto
set -euo pipefail
INDEX=${INDEX:-human2.idx}
mkdir -p quant

for r1 in trimmed/*_R1_trimmed.fq.gz; do
    sample=$(basename "$r1" _R1_trimmed.fq.gz)
    kallisto quant -i "$INDEX" -o "quant/${sample}_kallisto_out" \
        "$r1" "trimmed/${sample}_R2_trimmed.fq.gz"
done
