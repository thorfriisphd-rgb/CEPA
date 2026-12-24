#!/usr/bin/env python3

"""CEPA v0.5 automated regression suite."""

import csv
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

LIGASE = ROOT / "examples/Operation_Ligase"
SYNTHETIC = ROOT / "examples/Synthetic_control"

OUTPUT = ROOT / "output"
OUTPUT.mkdir(exist_ok=True)

WORK = Path(tempfile.mkdtemp(
    prefix="regression_",
    dir=OUTPUT
))


def require(condition, message):
    if not condition:
        raise SystemExit(f"FAIL: {message}")


def heading(title):
    print("\n" + "=" * 60, flush=True)
    print(title, flush=True)
    print("=" * 60, flush=True)


def run(script, *args):
    subprocess.run(
        [sys.executable, "-u", str(script),
         *map(str, args)],
        cwd=ROOT,
        check=True
    )


def verify_hashes(directory, manifest, count):

    entries = [
        line for line in manifest.read_text().splitlines()
        if line.strip()
    ]

    require(
        len(entries) == count,
        f"Expected {count} fingerprint entries"
    )

    subprocess.run(
        ["sha256sum", "-c", str(manifest)],
        cwd=directory,
        check=True
    )

    print(f"PASS: {count} SHA-256 fingerprints")


def read_tsv(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


heading("[1/4] Operation Ligase regression")

ligase_output = WORK / "Operation_Ligase"

run(
    ROOT / "run_pipeline.py",
    "--project", LIGASE,
    "--output", ligase_output
)

verify_hashes(
    ligase_output,
    LIGASE / "baseline/expected/SHA256SUMS",
    20
)


heading("[2/4] Specialised RNL2 regression")

rnl2_output = WORK / "RNL2_audit"

run(
    LIGASE / "verify_rnl2.py",
    "--output", rnl2_output
)

verify_hashes(
    rnl2_output,
    LIGASE / "baseline/specialised/SHA256SUMS",
    2
)


heading("[3/4] Independent synthetic project")

synthetic_output = WORK / "Synthetic_control"

run(
    ROOT / "run_pipeline.py",
    "--project", SYNTHETIC,
    "--output", synthetic_output
)


heading("[4/4] Independent numerical validation")

fields = [
    "Core_length",
    "Identical",
    "Identity_pct",
    "Coverage_pct",
    "Insertions",
    "Deletions"
]

# Hand-calculated expectations, independent of CEPA output.

expected = {
    "ALPHA_core": {
        "alpha_ref": ["4", "4", "100.00", "100.00", "0", "0"],
        "alpha_A":   ["4", "3", "75.00", "75.00", "1", "1"],
        "alpha_B":   ["4", "3", "75.00", "100.00", "0", "0"]
    },

    "ALPHA_full": {
        "alpha_ref": ["6", "6", "100.00", "100.00", "0", "0"],
        "alpha_A":   ["6", "5", "83.33", "83.33", "1", "1"],
        "alpha_B":   ["6", "5", "83.33", "100.00", "0", "0"]
    },

    "BETA_core": {
        "beta_ref":   ["4", "4", "100.00", "100.00", "0", "0"],
        "beta_other": ["4", "2", "50.00", "75.00", "0", "1"]
    },

    "BETA_full": {
        "beta_ref":   ["6", "6", "100.00", "100.00", "0", "0"],
        "beta_other": ["6", "4", "66.67", "83.33", "0", "1"]
    }
}

checks = 0

for dataset, records in expected.items():

    path = (
        synthetic_output / "audit"
        / f"{dataset}_identity.tsv"
    )

    rows = read_tsv(path)

    require(
        len(rows) == len(records),
        f"{dataset}: incorrect record count"
    )

    lookup = {row["Species"]: row for row in rows}

    require(
        set(lookup) == set(records),
        f"{dataset}: unexpected sequence identifiers"
    )

    for seq_id, values in records.items():

        for field, expected_value in zip(fields, values):

            actual = lookup[seq_id][field]

            require(
                actual == expected_value,
                f"{dataset}/{seq_id}/{field}: "
                f"expected {expected_value}, got {actual}"
            )

            checks += 1

    print(f"PASS: {dataset}")

require(checks == 60, "Incorrect numerical check count")

print(f"PASS: {checks} independent numerical comparisons")


# Validate the conservation and coverage matrices.

expected_tables = {
    "CC_core_identity.tsv": [
        ["Unit_beta", "NA", "100.00"],
        ["Unit_ref", "100.00", "50.00"],
        ["Unit_dual", "A:75.00 / B:75.00", "NA"],
        ["Unit_empty", "NA", "NA"]
    ],

    "CC_core_coverage.tsv": [
        ["Unit_beta", "NA", "100.00"],
        ["Unit_ref", "100.00", "75.00"],
        ["Unit_dual", "A:75.00 / B:100.00", "NA"],
        ["Unit_empty", "NA", "NA"]
    ]
}

for filename, expected_rows in expected_tables.items():

    path = synthetic_output / "tables" / filename

    with path.open(newline="") as f:
        rows = list(csv.reader(f, delimiter="\t"))

    require(
        rows[0] == ["Taxon", "ALPHA", "BETA"],
        f"{filename}: incorrect column order"
    )

    require(
        rows[1:] == expected_rows,
        f"{filename}: unexpected table values or order"
    )

    print(f"PASS: {filename}")


for directory in (ligase_output, synthetic_output):

    for filename in ("index.html", "profiles.html"):

        path = directory / "html" / filename

        require(
            path.is_file() and path.stat().st_size > 0,
            f"Missing HTML report: {path}"
        )


heading("CEPA v0.5 REGRESSION SUITE COMPLETE")

print("PASS: 20 Operation Ligase fingerprints")
print("PASS: 2 specialised RNL2 fingerprints")
print("PASS: 60 independent numerical comparisons")
print("PASS: missing observations")
print("PASS: multiple candidates")
print("PASS: configured taxon order")
print("PASS: HTML report generation")
print(f"\nRegression outputs retained at:\n{WORK}")
print("\nALL REGRESSION TESTS PASSED")

