
#!/usr/bin/env python3

"""Operation Ligase — specialised dual-reference RNL2 audit."""

import argparse
import csv
import subprocess
import sys
from decimal import Decimal
from pathlib import Path

from Bio import AlignIO

PROJECT = Path(__file__).resolve().parent
ROOT = PROJECT.parent.parent

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output", required=True, type=Path)
args = parser.parse_args()

OUTPUT = args.output.resolve()
AUDIT = OUTPUT / "audit"


def require(condition, message):
    if not condition:
        raise ValueError(message)


require(not OUTPUT.exists(), "Output directory already exists")
require(
    not OUTPUT.is_relative_to(PROJECT),
    "Output must be outside the input project"
)

full = AlignIO.read(
    PROJECT / "alignments/RNL2_panel_full_length_aligned.fasta",
    "fasta"
)

require(
    len({r.id for r in full}) == len(full),
    "Duplicate sequence identifiers"
)

t4 = next(r for r in full if r.id == "T4_Rnl2")

cols = [
    i for i, aa in enumerate(str(t4.seq))
    if aa != "-"
]

require(len(cols) >= 249, "T4 reference too short")

core = full[:, cols[0]:cols[248] + 1]

legacy = AlignIO.read(
    PROJECT / "alignments/RNL2_panel_core_aligned.fasta",
    "fasta"
)


def signature(aln):
    return [(r.id, str(r.seq)) for r in aln]


require(
    signature(core) == signature(legacy),
    "Regenerated RNL2 core differs from legacy alignment"
)

print("PASS: RNL2 core alignment reproduced exactly")

AUDIT.mkdir(parents=True, exist_ok=False)

alignment = AUDIT / "RNL2_panel_core_aligned.fasta"

AlignIO.write(core, alignment, "fasta")

for reference in ("Hydra_vulgaris", "T4_Rnl2"):

    ref = next(r for r in core if r.id == reference)
    length = len(str(ref.seq).replace("-", ""))

    subprocess.run([
        sys.executable,
        str(ROOT / "scripts/core_identity.py"),
        "--alignment", str(alignment),
        "--reference", reference,
        "--start", "1",
        "--end", str(length),
        "--output",
        str(AUDIT / f"RNL2_{reference}_core_identity.tsv")
    ], check=True)

t4_core = next(r for r in core if r.id == "T4_Rnl2")
hydra = next(r for r in core if r.id == "Hydra_vulgaris")

mask = [
    i for i, aa in enumerate(t4_core.seq)
    if aa != "-"
]


def compare(a, b, columns):

    pairs = [
        (a.seq[i], b.seq[i])
        for i in columns
        if a.seq[i] != "-" and b.seq[i] != "-"
    ]

    n = len(pairs)
    identical = sum(x == y for x, y in pairs)

    return n, f"{100 * identical / n if n else 0:.2f}"


with (
    PROJECT / "baseline/results/2HVQ/RNL2_core_identity.tsv"
).open() as f:

    rows = list(csv.DictReader(f, delimiter="\t"))

old = {(r["Reference"], r["Taxon"]): r for r in rows}

require(len(old) == len(rows), "Duplicate legacy records")

seen = set()
checks = 0

for ref in (hydra, t4_core):

    for r in core:

        key = (ref.id, r.id)
        seen.add(key)

        n, pid = compare(
            ref, r, range(core.get_alignment_length())
        )

        na, pa = compare(ref, r, mask)

        values = {
            "Core_aligned": n,
            "Core_ID_pct": pid,
            "Anchored_aligned": na,
            "Anchored_ID_pct": pa
        }

        for field, value in values.items():

            require(
                Decimal(str(value)) == Decimal(old[key][field]),
                f"Mismatch: {key} {field}"
            )

            checks += 1

require(seen == set(old), "Legacy comparison set mismatch")

print("\n=== SPECIALISED RNL2 AUDIT ===")
print(f"PASS: {checks} legacy numerical comparisons")

for ref in ("Hydra_vulgaris", "T4_Rnl2"):

    r = next(r for r in full if r.id == ref)
    seq = str(r.seq)

    start = sum(aa != "-" for aa in seq[:cols[0]]) + 1
    end = sum(aa != "-" for aa in seq[:cols[248] + 1])

    print(f"{ref}: native reference interval {start}-{end}")
