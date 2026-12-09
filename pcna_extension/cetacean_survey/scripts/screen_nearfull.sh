#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."

for f in blast_results/*_all.tsv; do
    awk -F '\t' \
        '$3 > 90 &&
         ($8-$7+1)/$13 >= 0.99 &&
         ($8-$7+1)/$13 < 1 &&
         $11 <= 1e-5 &&
         $12 >= 200' \
        "$f" > "${f%_all.tsv}_nearfull.tsv"
done
