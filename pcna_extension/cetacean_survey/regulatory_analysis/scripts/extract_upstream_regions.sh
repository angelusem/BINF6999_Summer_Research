#!/usr/bin/env bash

set -euo pipefail

BASE="regulatory_analysis"
OUT="$BASE/sequences/upstream_1500bp"
WINDOW=1500

mkdir -p "$OUT"

# Extract retrocopy upstream coordinates
awk -v w="$WINDOW" 'BEGIN{OFS="\t"}
$13=="plus" && $7>=w+1 {
    print $2,$7-w-1,$7-1,$2,0,"+"
}' "$BASE/alignments/parent_mRNA_vs_own_RG_best.tsv" \
> "$OUT/RG_upstream.bed"

# Extract retrocopy upstream sequences
bedtools getfasta \
    -fi synteny/sequences/all_10kb_context.fasta \
    -bed "$OUT/RG_upstream.bed" \
    -s -nameOnly \
    -fo "$OUT/RG_upstream.fasta"

# Extract parental upstream sequences
while read -r species transcript; do

    awk -F '\t' -v name="${species}_parent" \
        -v w="$WINDOW" '
    BEGIN{OFS="\t"}
    $3=="mRNA" {
        if($7=="+")
            print $1,$4-w-1,$4-1,name,0,$7
        else if($7=="-")
            print $1,$5,$5+w,name,0,$7
    }' "$BASE/annotations/${species}_parent_PCNA.gff3" \
    > "$OUT/${species}_parent.bed"

    bedtools getfasta \
        -fi "genomes/${species}.fna" \
        -bed "$OUT/${species}_parent.bed" \
        -s -nameOnly \
        -fo "$OUT/${species}_parent.fasta"

done < "$BASE/metadata/parent_transcript_ids.tsv"

# Combine parental sequences
cat "$OUT/"*_parent.fasta > "$OUT/all_parents.fasta"

# Combine parents and retrocopies
cat "$OUT/all_parents.fasta" \
    "$OUT/RG_upstream.fasta" \
    > "$OUT/PCNA_upstream_1500bp.fasta"

# Validate output
seqkit stats "$OUT/PCNA_upstream_1500bp.fasta"

seqkit fx2tab -n -l "$OUT/PCNA_upstream_1500bp.fasta" \
    | tee "$OUT/sequence_lengths.tsv"

