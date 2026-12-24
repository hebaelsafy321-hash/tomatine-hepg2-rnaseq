#!/usr/bin/env bash
# Download the 12 paired-end runs (GEO: GSE308098) into data/
set -euo pipefail
mkdir -p data
for run in SRR354072{02..05} SRR354072{19..26}; do
    prefetch "$run"
    fasterq-dump "$run" --split-files -O data
done
