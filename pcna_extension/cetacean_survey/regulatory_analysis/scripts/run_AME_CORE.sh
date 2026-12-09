#!/usr/bin/env bash
set -euo pipefail

BASE="regulatory_analysis"
MOTIFS="$BASE/motifs/JASPAR2026_CORE_vertebrates.meme"

N=$(grep -c '^MOTIF ' "$MOTIFS")

for group in parent RG1 RG2; do

    echo "===== Running AME: $group ====="

    ame \
        --text \
        --control --shuffle-- \
        --kmer 2 \
        --seed 1 \
        --method fisher \
        --scoring avg \
        --evalue-report-threshold "$N" \
        --noseq \
        "$BASE/sequences/AME/${group}.fasta" \
        "$MOTIFS" > "$BASE/results/AME_CORE_${group}.tsv"

done
