#!/usr/bin/env bash
set -euo pipefail

BASE="regulatory_analysis"
INPUT="$BASE/sequences/upstream_1500bp/PCNA_upstream_1500bp_final.fasta"
MOTIFS="$BASE/motifs/JASPAR2026_CORE_vertebrates.meme"
BACKGROUND="$BASE/motifs/PCNA_upstream_background.txt"

fasta-get-markov -m 0 "$INPUT" "$BACKGROUND"

fimo \
    --o "$BASE/results/FIMO_CORE_vertebrates" \
    --bfile "$BACKGROUND" \
    --thresh 1e-4 \
    --max-stored-scores 1000000 \
    "$MOTIFS" \
    "$INPUT"
