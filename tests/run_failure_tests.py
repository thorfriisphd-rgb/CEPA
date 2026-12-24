#!/usr/bin/env python3

"""CEPA v0.5 negative-path validation suite."""

import csv
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / "examples/Synthetic_control"

OUTPUT = ROOT / "output"
OUTPUT.mkdir(exist_ok=True)

WORK = Path(tempfile.mkdtemp(
    prefix="failure_tests_",
    dir=OUTPUT
))


def modify_tsv(path, modifier):

    with path.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames
        rows = list(reader)

    modifier(rows)

    with path.open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def duplicate_reference(project):

    path = project / "alignments/ALPHA.fasta"

    with path.open("a") as f:
        f.write("\n>alpha_ref\nAK-LGWT\n")


def execute(project, destination, log):

    result = subprocess.run(
        [
            sys.executable, "-u",
            str(ROOT / "run_pipeline.py"),
            "--project", str(project),
            "--output", str(destination)
        ],
        cwd=ROOT,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True
    )

    log.write_text(result.stdout)

    return result


cases = [
    (
        "01_missing_alignment",
        lambda p: (p / "alignments/ALPHA.fasta").unlink()
    ),
    (
        "02_missing_configuration",
        lambda p: (p / "config/core_sequence_map.tsv").unlink()
    ),
    (
        "03_invalid_core_interval",
        lambda p: modify_tsv(
            p / "config/core_manifest.tsv",
            lambda rows: rows[0].update(End="999999")
        )
    ),
    (
        "04_missing_reference",
        lambda p: modify_tsv(
            p / "config/core_manifest.tsv",
            lambda rows: rows[0].update(
                Reference="NONEXISTENT_REFERENCE"
            )
        )
    ),
    (
        "05_duplicate_fasta_identifier",
        duplicate_reference
    ),
    (
        "06_duplicate_sequence_mapping",
        lambda p: modify_tsv(
            p / "config/core_sequence_map.tsv",
            lambda rows: rows.append(dict(rows[0]))
        )
    ),
    (
        "07_unmapped_sequence",
        lambda p: modify_tsv(
            p / "config/core_sequence_map.tsv",
            lambda rows: rows.pop()
        )
    ),
    (
        "08_duplicate_taxon_order",
        lambda p: modify_tsv(
            p / "config/taxon_order.tsv",
            lambda rows: rows.append(dict(rows[0]))
        )
    ),
    (
        "09_existing_output_directory",
        lambda p: None
    )
]

print("=== CEPA FAILURE-MODE TEST SUITE ===")
print(f"Test workspace: {WORK}")

# Confirm that valid input works in the same environment.

control = execute(
    SOURCE,
    WORK / "positive_control",
    WORK / "positive_control.log"
)

if control.returncode != 0:
    raise SystemExit(
        "FAIL: positive control failed. "
        "Inspect positive_control.log"
    )

print("PASS: valid-input positive control")

passed = 0
failed = 0

for name, mutate in cases:

    print("\n" + "=" * 60)
    print(name)

    case = WORK / name
    case.mkdir()

    project = case / "project"
    destination = case / "generated"

    shutil.copytree(SOURCE, project)
    mutate(project)

    sentinel = None

    if name == "09_existing_output_directory":
        destination.mkdir()
        sentinel = destination / "DO_NOT_OVERWRITE.txt"
        sentinel.write_text("Existing data must be preserved\n")

    result = execute(
        project,
        destination,
        case / "pipeline.log"
    )

    reports = list(destination.glob("html/*.html"))

    completed = (
        "PIPELINE COMPLETE ===" in result.stdout
    )

    preserved = (
        sentinel is None
        or (
            sentinel.is_file()
            and sentinel.read_text()
            == "Existing data must be preserved\n"
        )
    )

    if (
        result.returncode != 0
        and not reports
        and not completed
        and preserved
    ):
        print(f"PASS: invalid input rejected")
        print(f"Exit status: {result.returncode}")
        passed += 1
    else:
        print("FAIL: unsafe or unexpected behaviour")
        print(f"Exit status: {result.returncode}")
        print(f"HTML reports generated: {len(reports)}")
        failed += 1

    lines = [
        line for line in result.stdout.splitlines()
        if line.strip()
    ]

    print("Diagnostic:")
    for line in lines[-6:]:
        print(" ", line)

print("\n" + "=" * 60)
print("=== CEPA FAILURE-MODE RESULTS ===")
print(f"Passed: {passed}/{len(cases)}")
print(f"Failed: {failed}/{len(cases)}")
print(f"Diagnostic logs: {WORK}")

if failed:
    raise SystemExit(1)

print("ALL FAILURE-MODE TESTS PASSED")
