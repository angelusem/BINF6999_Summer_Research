from Bio import AlignIO
import csv
from collections import Counter

# Load three-sequence alignment
alignment = AlignIO.read(
    "diagnostic_sites/BDolphin_parent_RG_aligned.fasta",
    "fasta"
)

assert len(alignment) == 3

# Identify sequences using their confirmed identifiers
parent = next(
    r for r in alignment
    if r.id == "BottlenosDolphin_parent"
)

rg1 = next(
    r for r in alignment
    if r.id.startswith("NC_047040.1:")
)

rg2 = next(
    r for r in alignment
    if r.id.startswith("NC_047038.1:")
)

print("Parent:", parent.id)
print("RG1:", rg1.id)
print("RG2:", rg2.id)

# Convert sequences to uppercase
parent_seq = str(parent.seq).upper()
rg1_seq = str(rg1.seq).upper()
rg2_seq = str(rg2.seq).upper()

# Initialize ungapped sequence coordinates
parent_pos = 0
rg1_pos = 0
rg2_pos = 0

sites = []
counts = Counter()

for col, (p, r1, r2) in enumerate(
    zip(parent_seq, rg1_seq, rg2_seq),
    start=1
):

    # Track positions independently for each sequence
    if p != "-":
        parent_pos += 1

    if r1 != "-":
        rg1_pos += 1

    if r2 != "-":
        rg2_pos += 1

    # Exclude gaps and ambiguous nucleotides
    if not all(b in "ACGT" for b in (p, r1, r2)):
        counts["Gap_or_ambiguous"] += 1
        continue

    # Categorize nucleotide differences
    if p == r1 == r2:
        counts["Conserved"] += 1
        continue

    elif r1 != p and r1 != r2 and p == r2:
        category = "RG1_specific"

    elif r2 != p and r2 != r1 and p == r1:
        category = "RG2_specific"

    elif p != r1 and p != r2 and r1 == r2:
        category = "Parent_specific"

    elif len({p, r1, r2}) == 3:
        category = "Three_way"

    else:
        continue

    counts[category] += 1

    sites.append([
        col,
        parent_pos,
        p,
        rg1_pos,
        r1,
        rg2_pos,
        r2,
        category
    ])

# Write diagnostic site table
with open(
    "diagnostic_sites/BDolphin_diagnostic_sites.tsv",
    "w"
) as f:

    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "Alignment_position",
        "Parent_position",
        "Parent_base",
        "RG1_position",
        "RG1_base",
        "RG2_position",
        "RG2_base",
        "Category"
    ])

    writer.writerows(sites)

# Print summary
print("\nAlignment length:", len(parent_seq))

print("\nUngapped sequence lengths:")
print("Parent:", parent_pos)
print("RG1:", rg1_pos)
print("RG2:", rg2_pos)

print("\nSite categories:")

for category, count in sorted(counts.items()):
    print(f"{category}: {count}")

print("\nTotal variable nucleotide positions:", len(sites))

print(
    "RG1/RG2 distinguishing positions:",
    counts["RG1_specific"]
    + counts["RG2_specific"]
    + counts["Three_way"]
)
