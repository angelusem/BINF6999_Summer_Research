#!/usr/bin/env bash

set -euo pipefail

BASE="regulatory_analysis"
OUT="$BASE/sequences/upstream_1500bp"
WINDOW=1500

# Bowhead parental transcript start:
# Supported by both Trinity alignment and MAKER annotation.
PARENT_START=106274

# Bowhead RG1 transcript-homology start:
# Supported by the species-specific Trinity transcript alignment.
RG_START=9843

# Extract bowhead parental upstream region
printf "scaffold_1237\t%s\t%s\tBowhead_parent\t0\t+\n" \
    "$((PARENT_START-WINDOW-1))" \
    "$((PARENT_START-1))" \
    > "$OUT/Bowhead_parent_upstream.bed"

bedtools getfasta \
    -fi genomes/bowhead.fna \
    -bed "$OUT/Bowhead_parent_upstream.bed" \
    -s -nameOnly \
    -fo "$OUT/Bowhead_parent_upstream.fasta"

# Extract bowhead RG1 upstream region
printf "Bowhead_RG1\t%s\t%s\tBowhead_RG1\t0\t+\n" \
    "$((RG_START-WINDOW-1))" \
    "$((RG_START-1))" \
    > "$OUT/Bowhead_RG1_upstream.bed"

bedtools getfasta \
    -fi synteny/sequences/all_10kb_context.fasta \
    -bed "$OUT/Bowhead_RG1_upstream.bed" \
    -s -nameOnly \
    -fo "$OUT/Bowhead_RG1_upstream.fasta"

# Combine all 28 sequences and remove strand suffixes
cat "$OUT/all_parents.fasta" \
    "$OUT/Bowhead_parent_upstream.fasta" \
    "$OUT/RG_upstream.fasta" \
    "$OUT/Bowhead_RG1_upstream.fasta" \
    | seqkit replace -p '\([+-]\)$' -r '' \
    > "$OUT/PCNA_upstream_1500bp_final.fasta"

# Validate final dataset
seqkit stats "$OUT/PCNA_upstream_1500bp_final.fasta"

seqkit fx2tab -n -l \
    "$OUT/PCNA_upstream_1500bp_final.fasta" \
    | tee "$OUT/final_sequence_lengths.tsv"

# Verify sequence count, length and unique IDs
awk '
{
    if ($2 != 1500 || seen[$1]++) bad=1
}
END {
    if (NR != 28 || bad) {
        print "VALIDATION FAILED"
        exit 1
    }
    print "VALIDATION PASSED: 28 unique sequences of 1500 bp"
}' "$OUT/final_sequence_lengths.tsv"

