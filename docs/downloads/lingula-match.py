"""Match the Lingula v3.0 expression clusters to reference proteins."""
from collections import defaultdict
import csv
import re


def fasta(path):
    identifier = None
    sequence = []
    with open(path) as source:
        for line in source:
            if line.startswith(">"):
                if identifier:
                    yield identifier, "".join(sequence).rstrip("*")
                identifier = line[1:].split()[0]
                sequence = []
            else:
                sequence.append(line.strip())
    if identifier:
        yield identifier, "".join(sequence).rstrip("*")


by_sequence = defaultdict(set)
for protein, sequence in fasta("lan_v3.0_pep.fasta"):
    by_sequence[sequence].add(protein)

by_cluster = defaultdict(set)
by_protein = defaultdict(set)
for transcript, sequence in fasta("lan_transcriptome_prot.fa"):
    cluster = re.sub(r"_seq\d+$", "", transcript)
    for protein in by_sequence.get(sequence, ()):
        by_cluster[cluster].add(protein)
        by_protein[protein].add(cluster)

matched = {}
for cluster, proteins in by_cluster.items():
    if len(proteins) == 1:
        protein = next(iter(proteins))
        if len(by_protein[protein]) == 1:
            matched[cluster] = protein

with open("trans_counts_LG.TMM.EXPR.matrix") as source, open("lingula-matched.tsv", "w", newline="") as output:
    rows = csv.reader(source, delimiter="\t")
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    writer.writerow(["gene_id"] + next(rows)[1:])
    count = 0
    for cluster, *values in rows:
        if cluster in matched:
            writer.writerow([matched[cluster]] + values)
            count += 1
print(f"{count:,} expression clusters with one-to-one exact peptide matches")
