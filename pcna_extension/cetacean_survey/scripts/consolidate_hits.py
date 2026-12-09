import csv
from pathlib import Path

assemblies = dict(
    line.strip().split("|")
    for line in open("metadata/assemblies.txt")
    if line.strip()
)

header = [
    "species", "assembly", "screening_category", "candidate_id",
    "qseqid", "sseqid", "pident", "length", "mismatch",
    "gapopen", "qstart", "qend", "sstart", "send",
    "evalue", "bitscore", "qlen", "qcovhsp", "sstrand",
    "genomic_span_bp", "exact_query_coverage_pct"
]

with open("blast_results/PCNA_candidates.csv", "w") as out:
    writer = csv.writer(out)
    writer.writerow(header)

    for species, assembly in assemblies.items():
        count = 0

        for category in ["strict", "nearfull"]:
            path = Path(f"blast_results/{species}_{category}.tsv")

            with path.open() as f:
                for line in f:
                    r = line.strip().split("\t")

                    count += 1
                    candidate = f"{species}_candidate{count}"

                    span = abs(int(r[9]) - int(r[8])) + 1
                    coverage = 100 * (
                        int(r[7]) - int(r[6]) + 1
                    ) / int(r[12])

                    writer.writerow([
                        species, assembly, category, candidate,
                        *r, span, f"{coverage:.6f}"
                    ])
