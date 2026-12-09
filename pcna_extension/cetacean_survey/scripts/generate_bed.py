import csv
from pathlib import Path
from collections import defaultdict

records = defaultdict(list)

with open("blast_results/PCNA_candidates.csv") as f:
    for r in csv.DictReader(f):

        species = r["species"]
        accession = r["sseqid"]

        # Normalize BLAST sequence identifiers
        if accession.startswith(("ref|", "gb|", "lcl|", "emb|", "dbj|")):
            accession = accession.split("|")[1]

        start = min(int(r["sstart"]), int(r["send"]))
        end = max(int(r["sstart"]), int(r["send"]))

        strand = "+" if r["sstrand"] == "plus" else "-"

        # Previously validated RG1 boundary adjustment
        if (
            species == "bottlenose"
            and accession == "NC_047040.1"
            and start == 1533062
            and end == 1533838
            and strand == "+"
        ):
            start = 1533061

        records[species].append([
            accession,
            start - 1,
            end,
            r["candidate_id"],
            0,
            strand
        ])

for species, rows in records.items():
    path = Path(f"bed/{species}_candidates.bed")

    with path.open("w") as out:
        for row in rows:
            out.write("\t".join(map(str, row)) + "\n")

    print(species, len(rows), "candidates")
