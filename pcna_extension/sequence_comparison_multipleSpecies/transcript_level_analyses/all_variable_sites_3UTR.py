import argparse
from Bio import AlignIO
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("alignment")
parser.add_argument("reference_id")
parser.add_argument("--out-prefix", required=True)
args = parser.parse_args()

aln = AlignIO.read(args.alignment, "fasta")
names = [r.id for r in aln]
seqs = [str(r.seq).upper() for r in aln]
ref = seqs[names.index(args.reference_id)]

start = len(ref) - len(ref.lstrip("-"))
end = len(ref.rstrip("-"))

rows = []

for col in range(start, end):
    bases = [seq[col] for seq in seqs]

    if len(set(bases)) == 1:
        continue

    row = {"AlignPos": col + 1}

    for name, seq in zip(names, seqs):
        row[f"{name}_base"] = seq[col]
        row[f"{name}_pos"] = (
            col + 1 - seq[:col+1].count("-")
            if seq[col] != "-" else None
        )

    row["AllDifferent"] = len(set(bases)) == len(seqs)
    row["Type"] = "INDEL" if "-" in bases else "substitution"
    rows.append(row)

pd.DataFrame(rows).to_csv(
    f"{args.out_prefix}_all_variable_sites.csv", index=False
)

print(f"Total variable sites: {len(rows)}")
