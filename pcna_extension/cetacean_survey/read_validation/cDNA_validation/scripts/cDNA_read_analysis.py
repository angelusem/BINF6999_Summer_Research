
from Bio import AlignIO
from pathlib import Path
from collections import Counter
from statistics import median
import csv

reference_names = ["Parent", "RG1", "RG2"]

with open("results/cDNA_read_support.tsv", "w") as f:

    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "Sample", "ReadID", "Sites_covered",
        "Parent_support", "RG1_support", "RG2_support",
        "Parent_unique", "RG1_unique", "RG2_unique",
        "Parent_positions", "RG1_positions", "RG2_positions"
    ])

    for file in sorted(Path("alignments").glob("*_aligned.fasta")):

        sample = file.stem.removesuffix("_aligned")
        aln = AlignIO.read(file, "fasta")

        refs = {
            r.id.removeprefix("_R_"): str(r.seq).upper()
            for r in aln
            if r.id.removeprefix("_R_") in reference_names
        }

        if not {"Parent", "RG1"}.issubset(refs):
            raise ValueError(f"Missing references: {sample}")

        names = list(refs)
        length = aln.get_alignment_length()

        # Identify variable nucleotide positions
        sites = [
            i for i in range(length)
            if all(refs[n][i] in "ACGT" for n in names)
            and len({refs[n][i] for n in names}) > 1
        ]

        # Identify nucleotides unique to each reference
        unique = {
            n: [
                i for i in sites
                if all(
                    refs[n][i] != refs[m][i]
                    for m in names if m != n
                )
            ]
            for n in names
        }

        distributions = {n: Counter() for n in names}
        agreement = {n: [] for n in names}
        total = 0
        eligible = 0

        for read in aln:

            rid = read.id.removeprefix("_R_")

            if rid in names:
                continue

            total += 1
            seq = str(read.seq).upper()

            covered = [
                i for i in sites if seq[i] in "ACGT"
            ]

            support = {
                n: sum(seq[i] == refs[n][i] for i in covered)
                for n in names
            }

            positions = {
                n: [
                    i + 1 for i in unique[n]
                    if seq[i] == refs[n][i]
                ]
                for n in names
            }

            for n in names:
                distributions[n][len(positions[n])] += 1

            if len(covered) >= 10:
                eligible += 1

                for n in names:
                    agreement[n].append(
                        support[n] / len(covered)
                    )

            writer.writerow(
                [sample, rid, len(covered)]
                + [support.get(n, "NA") for n in reference_names]
                + [
                    len(positions[n]) if n in names else "NA"
                    for n in reference_names
                ]
                + [
                    ",".join(map(str, positions[n]))
                    if n in names else "NA"
                    for n in reference_names
                ]
            )

        print("\n" + "=" * 60)
        print(sample)
        print("Total reads:", total)
        print("Reads covering >=10 variable sites:", eligible)
        print("Variable reference positions:", len(sites))

        for n in names:

            print("\nReference:", n)
            print("Unique diagnostic positions:", len(unique[n]))

            if agreement[n]:
                print(
                    "Median nucleotide agreement:",
                    round(100 * median(agreement[n]), 2),
                    "%"
                )

            print(
                "Unique nucleotide support distribution:",
                sorted(distributions[n].items())
            )
