#!/usr/bin/env bash
# FastQC on raw reads, Trimmomatic, then FastQC on trimmed reads
set -euo pipefail
ADAPTERS=${ADAPTERS:-adaptor.fa}
mkdir -p trimmed qc/raw qc/trimmed

for r1 in data/*_1.fastq; do
    sample=$(basename "$r1" _1.fastq)
    r2="data/${sample}_2.fastq"

    fastqc -o qc/raw "$r1" "$r2"
    trimmomatic PE "$r1" "$r2" \
        "trimmed/${sample}_R1_trimmed.fq.gz" "trimmed/${sample}_R1_drop.fq.gz" \
        "trimmed/${sample}_R2_trimmed.fq.gz" "trimmed/${sample}_R2_drop.fq.gz" \
        ILLUMINACLIP:"$ADAPTERS":2:30:10:2:True LEADING:3 TRAILING:3 MINLEN:4
    fastqc -o qc/trimmed "trimmed/${sample}_R1_trimmed.fq.gz" "trimmed/${sample}_R2_trimmed.fq.gz"
done
