import csv
from pathlib import Path

parents = {}

with open("metadata/parental_loci.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        parents.setdefault(r["species"], []).append(r)

with open("metadata/locus_validation.csv", "w") as out:
    writer = csv.writer(out)

    writer.writerow([
        "species", "candidate", "retrocopy_accession",
        "retrocopy_start", "retrocopy_end", "retrocopy_strand",
        "parent_accession", "parent_start", "parent_end",
        "parent_strand", "locus_status"
    ])

    for f in sorted(Path("bed").glob("*_candidates.bed")):
        species = f.name.removesuffix("_candidates.bed")

        for line in f.read_text().splitlines():
            chrom, start, end, candidate, score, strand = line.split("\t")

            # Convert BED to 1-based inclusive coordinates
            start = int(start) + 1
            end = int(end)

            if species not in parents:
                print(candidate, "MISSING PARENT")
                continue

            for p in parents[species]:
                ps = int(p["start"])
                pe = int(p["end"])

                if chrom != p["accession"]:
                    status = "Different sequence accession"
                elif end < ps or start > pe:
                    status = "Same accession, distinct locus"
                else:
                    status = "Overlapping parental locus"

                writer.writerow([
                    species, candidate, chrom,
                    start, end, strand,
                    p["accession"], ps, pe,
                    p["strand"], status
                ])

                print(candidate, status, sep="\t")
