#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."

while IFS='|' read -r name accession; do

    echo "EXTRACTING: $name"

    bedtools getfasta \
        -fi "genomes/${name}.fna" \
        -bed "bed/${name}_candidates.bed" \
        -s \
        -nameOnly \
        -fo "extracted/${name}_candidates.fasta"

done < metadata/assemblies.txt
