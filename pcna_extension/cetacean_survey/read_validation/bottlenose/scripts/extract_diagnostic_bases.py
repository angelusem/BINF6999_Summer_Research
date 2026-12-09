import csv
import pysam
from pathlib import Path
from collections import Counter

MIN_BASE_QUALITY = 20

# Load diagnostic site table
with open(
    "diagnostic_sites/BDolphin_diagnostic_sites_context.tsv"
) as f:

    sites = list(csv.DictReader(f, delimiter="\t"))

print("Diagnostic sites loaded:", len(sites))

output = Path("results/diagnostic_bases_per_read.tsv")

with output.open("w") as out:

    writer = csv.writer(out, delimiter="\t")

    writer.writerow([
        "Sample",
        "Mapping_reference",
        "ReadID",
        "Read_length",
        "Read_position",
        "Alignment_position",
        "Context_position",
        "Category",
        "Parent_base",
        "RG1_base",
        "RG2_base",
        "Observed_base",
        "Base_quality",
        "Mapping_quality",
        "Matches_parent",
        "Matches_RG1",
        "Matches_RG2",
        "Distance_from_read_end"
    ])

    for bam_path in sorted(Path("bam").glob("*.bam")):

        sample, copy = bam_path.stem.rsplit("_vs_", 1)

        print("Processing:", sample, copy)

        # Convert one-based context positions
        # to zero-based pysam coordinates
        position_lookup = {
            int(site[f"{copy}_context_position"]) - 1: site
            for site in sites
        }

        counts = Counter()

        with pysam.AlignmentFile(bam_path, "rb") as bam:

            for read in bam.fetch(until_eof=True):

                if (
                    read.is_unmapped
                    or read.is_secondary
                    or read.is_supplementary
                ):
                    continue

                if (
                    read.query_sequence is None
                    or read.query_qualities is None
                ):
                    continue

                sequence = read.query_sequence.upper()
                qualities = read.query_qualities

                for qpos, rpos in read.get_aligned_pairs(
                    matches_only=True
                ):

                    if rpos not in position_lookup:
                        continue

                    site = position_lookup[rpos]

                    base = sequence[qpos]
                    quality = qualities[qpos]

                    if quality < MIN_BASE_QUALITY:
                        continue

                    if base not in "ACGT":
                        continue

                    distance_from_end = min(
                        qpos,
                        len(sequence) - 1 - qpos
                    )

                    writer.writerow([
                        sample,
                        copy,
                        read.query_name,
                        len(sequence),
                        qpos + 1,
                        site["Alignment_position"],
                        rpos + 1,
                        site["Category"],
                        site["Parent_base"],
                        site["RG1_base"],
                        site["RG2_base"],
                        base,
                        quality,
                        read.mapping_quality,
                        int(base == site["Parent_base"]),
                        int(base == site["RG1_base"]),
                        int(base == site["RG2_base"]),
                        distance_from_end
                    ])

                    counts["Accepted_calls"] += 1

        print(dict(counts))

print("Results saved to:", output)
