from Bio import SeqIO
from Bio.Align import PairwiseAligner
import csv

species_prefix = {
    "blue": "BlueWhale",
    "beluga": "BelugaWhale",
    "narwhal": "Narwhal",
    "pygmyspermW": "PygmySpermWhale"
}

def normalize(seq):
    return str(seq).upper().replace("-", "")

original = {
    r.id: normalize(r.seq)
    for r in SeqIO.parse(
        "previous_sequences/PCNA_original_12cet.fasta",
        "fasta"
    )
}

aligner = PairwiseAligner()
aligner.mode = "global"
aligner.match_score = 2
aligner.mismatch_score = -3
aligner.open_gap_score = -5
aligner.extend_gap_score = -1

with open("metadata/sequence_discrepancies.csv", "w") as out, \
     open("metadata/discrepancy_alignments.txt", "w") as report:

    writer = csv.writer(out)

    writer.writerow([
        "species", "candidate", "original_retrocopy",
        "original_length", "extracted_length",
        "alignment_length", "matches", "mismatches",
        "insertions", "deletions", "identity_pct"
    ])

    for species, prefix in species_prefix.items():

        refs = {
            k: v for k, v in original.items()
            if k.startswith(prefix + "_RG")
        }

        for r in SeqIO.parse(
            f"extracted/{species}_candidates.fasta", "fasta"
        ):
            new = normalize(r.seq)

            if new in refs.values():
                continue

            for ref_id, old in refs.items():

                aln = aligner.align(old, new)[0]

                a = aln[0]
                b = aln[1]

                matches = sum(
                    x == y for x, y in zip(a, b)
                )

                mismatches = sum(
                    x != y and x != "-" and y != "-"
                    for x, y in zip(a, b)
                )

                insertions = a.count("-")
                deletions = b.count("-")

                identity = 100 * matches / len(a)

                writer.writerow([
                    species, r.id, ref_id,
                    len(old), len(new), len(a),
                    matches, mismatches,
                    insertions, deletions,
                    round(identity, 6)
                ])

                print(
                    species, r.id, ref_id,
                    f"Identity={identity:.3f}%",
                    f"Substitutions={mismatches}",
                    f"Insertions={insertions}",
                    f"Deletions={deletions}",
                    sep="\t"
                )

                report.write(
                    f"\n{r.id} vs {ref_id}\n"
                )
                report.write(str(aln) + "\n")
