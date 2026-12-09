#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."

{
    printf "species\taccession\tstart\tend\tstrand\tgene_span_bp\n"

    for f in annotations/*.gff3; do
        name=$(basename "$f" .gff3)

        awk -F '\t' -v species="$name" '
        BEGIN {OFS="\t"}
        $3=="gene" && $9 ~ /(^|;)Name=PCNA(;|$)/ {
            print species,$1,$4,$5,$7,$5-$4+1
        }' "$f"
    done
} > metadata/parental_loci.tsv
