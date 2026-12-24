
#!/usr/bin/env python3

"""CEPA v0.5 — Project-independent analytical runner."""

import argparse
import csv
import re
import subprocess
import sys
from pathlib import Path

from Bio import AlignIO


def main():

    parser = argparse.ArgumentParser(
        description="CEPA core and full-length analysis"
    )

    parser.add_argument("--project", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)

    args = parser.parse_args()

    project = args.project.resolve()
    output = args.output.resolve()

    engine = Path(__file__).resolve().parent / "core_identity.py"
    manifest = project / "config" / "core_manifest.tsv"
    alignment_dir = project / "alignments"

    if output.exists():
        raise FileExistsError(f"Output already exists: {output}")

    if output.is_relative_to(project):
        raise ValueError("Output must be outside the input project")

    with manifest.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    if not rows:
        raise ValueError("Empty core manifest")

    families = set()
    jobs = []

    for row in rows:

        family = row["Family"]

        if not re.fullmatch(r"[A-Za-z0-9_-]+", family):
            raise ValueError(f"Invalid family name: {family}")

        if family in families:
            raise ValueError(f"Duplicate family: {family}")

        families.add(family)

        alignment = (alignment_dir / row["Alignment"]).resolve()

        if not alignment.is_relative_to(alignment_dir.resolve()):
            raise ValueError("Alignment path outside project")

        reference = row["Reference"]

        aln = AlignIO.read(alignment, "fasta")

        ids = [r.id for r in aln]

        if len(ids) != len(set(ids)):
            raise ValueError(f"Duplicate sequence IDs: {family}")

        refs = [r for r in aln if r.id == reference]

        if len(refs) != 1:
            raise ValueError(f"Invalid reference: {reference}")

        full_length = len(
            str(refs[0].seq).replace("-", "")
        )

        start = int(row["Start"])
        end = int(row["End"])

        if not 1 <= start <= end <= full_length:
            raise ValueError(f"Invalid core interval: {family}")

        jobs.append((
            family, alignment, reference,
            start, end, full_length
        ))

    audit = output / "audit"
    audit.mkdir(parents=True, exist_ok=False)

    for family, alignment, reference, start, end, length in jobs:

        print(f"\n=== {family} ===", flush=True)

        for mode, low, high in [
            ("core", start, end),
            ("full", 1, length)
        ]:

            subprocess.run([
                sys.executable,
                str(engine),
                "--alignment", str(alignment),
                "--reference", reference,
                "--start", str(low),
                "--end", str(high),
                "--output",
                str(audit / f"{family}_{mode}_identity.tsv")
            ], check=True)

    print("\n=== CEPA ANALYSIS COMPLETE ===")
    print(f"PASS: {len(families)} protein families")
    print(f"PASS: {2 * len(families)} analytical datasets")


if __name__ == "__main__":
    main()
