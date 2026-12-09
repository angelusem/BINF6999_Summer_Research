import csv
from pathlib import Path

with open("metadata/PCNA_genomic_hits.csv", "w") as out:
    writer = csv.writer(out)

    writer.writerow([
        "species", "accession", "genomic_start",
        "genomic_end", "strand", "genomic_span_bp",
        "query_start", "query_end", "identity_pct",
        "query_coverage_pct", "bitscore", "evalue"
    ])

    for f in sorted(Path("blast_results").glob("*_all.tsv")):

        species = f.name.removesuffix("_all.tsv")

        for line in f.read_text().splitlines():

            r = line.split("\t")
            start = min(int(r[8]), int(r[9]))
            end = max(int(r[8]), int(r[9]))
            coverage = 100 * (int(r[7])-int(r[6])+1)/int(r[12])

            writer.writerow([
                species, r[1], start, end, r[14],
                end-start+1, r[6], r[7], r[2],
                round(coverage, 6), r[11], r[10]
            ])
