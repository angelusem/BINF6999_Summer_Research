#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."

while IFS='|' read -r name accession; do

    echo "RUNNING BLASTn: $name"

    blastn \
        -task blastn \
        -query "cds/${name}_PCNA_CDS.fasta" \
        -db "blastdb/${name}" \
        -evalue 1e-5 \
        -num_threads 4 \
        -max_target_seqs 10000 \
        -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen qcovhsp sstrand" \
        -out "blast_results/${name}_all.tsv"

    awk -F '\t' \
        '$3 > 90 && $7 == 1 && $8 == $13 &&
         $11 <= 1e-5 && $12 >= 200' \
        "blast_results/${name}_all.tsv" \
        > "blast_results/${name}_strict.tsv"

    echo "COMPLETED: $name"

done < metadata/assemblies.txt
