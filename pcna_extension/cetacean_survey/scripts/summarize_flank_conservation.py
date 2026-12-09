import csv
from collections import defaultdict
from Bio import SeqIO

regions = ["upstream", "downstream", "context"]

with open("synteny/results/flank_conservation.csv", "w") as out:

    writer = csv.writer(out)
    writer.writerow([
        "region", "query", "subject",
        "comparison_group", "query_length",
        "covered_bp", "coverage_pct"
    ])

    for region in regions:

        if region == "context":
            fasta = "synteny/sequences/all_10kb_context.fasta"
        else:
            fasta = f"synteny/sequences/all_2kb_{region}.fasta"

        lengths = {
            r.id: len(r.seq)
            for r in SeqIO.parse(fasta, "fasta")
        }

        covered = defaultdict(set)

        with open(
            f"synteny/alignments/{region}_all_vs_all.tsv"
        ) as f:

            for line in f:
                r = line.strip().split("\t")

                q, s = r[0], r[1]
                identity = float(r[2])
                length = int(r[3])
                strand = r[12]

                if q == s:
                    continue

                if identity < 80 or length < 200:
                    continue

                if strand != "plus":
                    continue

                start = min(int(r[4]), int(r[5]))
                end = max(int(r[4]), int(r[5]))

                covered[q, s].update(
                    range(start, end + 1)
                )

        for q in lengths:
            for s in lengths:

                if q == s:
                    continue

                group = (
                    q.split("_")[-1] + "_vs_" +
                    s.split("_")[-1]
                )

                n = len(covered[q, s])

                writer.writerow([
                    region, q, s, group,
                    lengths[q], n,
                    round(100 * n / lengths[q], 4)
                ])
