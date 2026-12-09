from Bio import SeqIO
from pathlib import Path

mapping = dict(
    line.strip().split("\t")
    for line in open("metadata/retrocopy_mapping.tsv")
    if line.strip()
)

datasets = {
    "2kb_upstream": Path("flanking/2kb").glob("*_upstream.fasta"),
    "2kb_downstream": Path("flanking/2kb").glob("*_downstream.fasta"),
    "10kb_context": Path("flanking/10kb").glob("*_context.fasta")
}

for label, files in datasets.items():

    groups = {"RG1": [], "RG2": []}

    for f in sorted(files):
        for r in SeqIO.parse(f, "fasta"):

            candidate = r.id.split("(")[0]
            rg_name = mapping[candidate]

            r.id = rg_name
            r.description = ""

            group = rg_name.split("_")[-1]
            groups[group].append(r)

    for group, records in groups.items():

        output = f"synteny/sequences/{group}_{label}.fasta"

        SeqIO.write(records, output, "fasta")
        print(output, len(records), "sequences")
