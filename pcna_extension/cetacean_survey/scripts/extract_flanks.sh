#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."

mkdir -p flanking/{100bp,2kb,10kb}

while IFS='|' read -r name accession; do

    echo "PROCESSING: $name"

    genome="genomes/${name}.fna"
    sizes="metadata/genome_sizes/${name}.sizes"
    candidates="bed/${name}_candidates.bed"

    for distance in 100 2000; do

        if [[ "$distance" == 100 ]]; then
            folder="flanking/100bp"
        else
            folder="flanking/2kb"
        fi

        # Upstream
        bedtools flank \
            -i "$candidates" \
            -g "$sizes" \
            -l "$distance" -r 0 -s \
            > "$folder/${name}_upstream.bed"

        # Downstream
        bedtools flank \
            -i "$candidates" \
            -g "$sizes" \
            -l 0 -r "$distance" -s \
            > "$folder/${name}_downstream.bed"

        for direction in upstream downstream; do

            bedtools getfasta \
                -fi "$genome" \
                -bed "$folder/${name}_${direction}.bed" \
                -s -nameOnly \
                -fo "$folder/${name}_${direction}.fasta"

        done
    done

    # Retrocopy plus 10 kb on either side
    bedtools slop \
        -i "$candidates" \
        -g "$sizes" \
        -b 10000 \
        > "flanking/10kb/${name}_context.bed"

    bedtools getfasta \
        -fi "$genome" \
        -bed "flanking/10kb/${name}_context.bed" \
        -s -nameOnly \
        -fo "flanking/10kb/${name}_context.fasta"

    echo "COMPLETED: $name"

done < metadata/assemblies.txt
