from Bio import SeqIO
from pathlib import Path
import csv

species_prefix = {
    "bowhead": "Bowhead",
    "blue": "BlueWhale",
    "NArwhale": "NArightWhale",
    "humpback": "HumpbackWhale",
    "grey": "GrayWhale",
    "minke": "MinkeWhale",
    "beluga": "BelugaWhale",
    "narwhal": "Narwhal",
    "bottlenose": "BottlenoseDolphin",
    "orca": "Orca",
    "spermW": "SpermWhale",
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

header = [
    "species", "candidate", "extracted_length",
    "original_retrocopy", "original_length",
    "exact_match"
]

with open("metadata/sequence_validation.csv", "w") as out:
    writer = csv.writer(out)
    writer.writerow(header)

    for species, prefix in species_prefix.items():

        references = {
            k: v for k, v in original.items()
            if k.startswith(prefix + "_RG")
        }

        for r in SeqIO.parse(
            f"extracted/{species}_candidates.fasta",
            "fasta"
        ):
            seq = normalize(r.seq)

            for ref_id, ref_seq in references.items():

                match = seq == ref_seq

                writer.writerow([
                    species, r.id, len(seq),
                    ref_id, len(ref_seq), match
                ])

                if match:
                    print(
                        species, r.id, ref_id,
                        len(seq), "EXACT MATCH",
                        sep="\t"
                    )

            if not any(seq == s for s in references.values()):
                print(
                    species, r.id, len(seq),
                    "NO EXACT MATCH",
                    sep="\t"
                )
