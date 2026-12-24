#!/usr/bin/env python3

import argparse
import csv
from Bio import AlignIO

p = argparse.ArgumentParser()
p.add_argument("--alignment", required=True)
p.add_argument("--reference", required=True)
p.add_argument("--start", type=int, required=True)
p.add_argument("--end", type=int, required=True)
p.add_argument("--output", required=True)
args = p.parse_args()

aln = AlignIO.read(args.alignment, "fasta")
refs = [r for r in aln if r.id == args.reference]
assert len(refs) == 1, "Reference missing or duplicated"

ref = str(refs[0].seq).upper()
ref_length = len(ref.replace("-", ""))

assert 1 <= args.start <= args.end <= ref_length

columns = []
insert_columns = []
pos = 0

for i, aa in enumerate(ref):
    if aa != "-":
        pos += 1
        if args.start <= pos <= args.end:
            columns.append(i)
    elif args.start <= pos < args.end:
        insert_columns.append(i)

n = args.end - args.start + 1
assert len(columns) == n

fields = [
    "Species", "Core_length", "Identical",
    "Identity_pct", "Coverage_pct",
    "Insertions", "Deletions"
]

with open(args.output, "w") as f:
    writer = csv.writer(f, delimiter="\t")
    writer.writerow(fields)

    for r in aln:
        seq = str(r.seq).upper()

        identical = sum(
            seq[i] == ref[i] and seq[i] in
            "ACDEFGHIKLMNPQRSTVWY"
            for i in columns
        )

        deletions = sum(seq[i] == "-" for i in columns)
        insertions = sum(seq[i] != "-" for i in insert_columns)

        writer.writerow([
            r.id, n, identical,
            f"{100 * identical / n:.2f}",
            f"{100 * (n - deletions) / n:.2f}",
            insertions, deletions
        ])

print(f"Reference: {args.reference}")
print(f"Core: {args.start}-{args.end} ({n} aa)")
print(f"Sequences: {len(aln)}")
print(f"Output: {args.output}")
