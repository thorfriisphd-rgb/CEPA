
#!/usr/bin/env python3

"""CEPA v0.5 — Project-independent LaTeX tables."""

import argparse
import csv
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP

parser = argparse.ArgumentParser()
parser.add_argument("--project", required=True, type=Path)
parser.add_argument("--output", required=True, type=Path)
args = parser.parse_args()

PROJECT = args.project.resolve()
OUTPUT = args.output.resolve()

CONFIG = PROJECT / "config"
TABLES = OUTPUT / "tables"
OUT = OUTPUT / "latex"


def require(condition, message):
    if not condition:
        raise ValueError(message)


require(
    not OUTPUT.is_relative_to(PROJECT),
    "Output must be outside the input project"
)

require(not OUT.exists(), "LaTeX output already exists")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


identity = read(TABLES / "CC_core_identity.tsv")
coverage = read(TABLES / "CC_core_coverage.tsv")

families = [
    r["Family"]
    for r in read(CONFIG / "core_manifest.tsv")
]

require(bool(identity), "Empty identity table")
require(len(identity) == len(coverage), "Table length mismatch")

require(
    len({r["Taxon"] for r in identity}) == len(identity),
    "Duplicate taxon"
)

require(
    bool(families) and len(families) == len(set(families)),
    "Invalid family definitions"
)


def latex_escape(value):

    replacements = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}"
    }

    return "".join(
        replacements.get(char, char)
        for char in str(value)
    )


def optional_labels(filename, key):

    path = CONFIG / filename

    if not path.exists():
        return {}

    rows = read(path)
    result = {r[key]: r for r in rows}

    require(len(result) == len(rows), f"Duplicate labels: {path}")

    return result


family_labels = optional_labels("family_labels.tsv", "Family")
taxon_labels = optional_labels("taxon_labels.tsv", "Taxon_key")

require(
    set(family_labels) <= set(families),
    "Unresolved family label"
)

require(
    set(taxon_labels) <= {r["Taxon"] for r in identity},
    "Unresolved taxon label"
)


def taxon_label(key):

    if key not in taxon_labels:
        return r"\textit{" + latex_escape(key.replace("_", " ")) + "}"

    config = taxon_labels[key]

    style = config["Style"]
    label = latex_escape(config["Label"])

    if style == "plain":
        return label

    if style == "italic":
        return r"\textit{" + label + "}"

    if style == "stacked":
        detail = latex_escape(config["Detail"])

        return (
            r"\shortstack[l]{"
            + label + r"\\" + detail + "}"
        )

    raise ValueError(f"Unknown label style: {style}")


def parse(value):

    if value == "NA":
        return {}

    values = {}

    for item in value.split(" / "):

        if ":" in item:
            label, number = item.split(":", 1)
        else:
            label, number = "", item

        require(label not in values, f"Duplicate candidate: {value}")

        pct = Decimal(number)

        require(
            pct.is_finite() and 0 <= pct <= 100,
            f"Invalid percentage: {number}"
        )

        values[label] = str(
            pct.quantize(
                Decimal("0.1"),
                rounding=ROUND_HALF_UP
            )
        )

    return values


def cell(i, c, mode):

    a, b = parse(i), parse(c)

    require(a.keys() == b.keys(), f"Candidate mismatch: {i}, {c}")

    if not a:
        return r"\textemdash"

    parts = []

    for label in a:

        if mode == "combined":
            value = f"{a[label]} / {b[label]}"
        elif mode == "identity":
            value = a[label]
        else:
            value = b[label]

        parts.append(
            f"{latex_escape(label)}: {value}" if label else value
        )

    if len(parts) == 1:
        return parts[0]

    return r"\shortstack[r]{" + r"\\".join(parts) + "}"


reports = {}

for mode in ("combined", "identity", "coverage"):

    columns = "l" + "r" * len(families)

    lines = [
        r"\begin{tabular}{@{}" + columns + "@{}}",
        r"\toprule"
    ]

    header = ["Taxon"] + [
        latex_escape(family_labels.get(f, {}).get("Label", f))
        for f in families
    ]

    lines.append(" & ".join(header) + r" \\")
    lines.append(r"\midrule")

    for i, c in zip(identity, coverage):

        require(i["Taxon"] == c["Taxon"], "Taxon order mismatch")
        require(list(i)[1:] == families, "Identity column mismatch")
        require(list(c)[1:] == families, "Coverage column mismatch")

        row = [taxon_label(i["Taxon"])]

        for family in families:
            row.append(cell(i[family], c[family], mode))

        lines.append(" & ".join(row) + r" \\")

    lines.extend([
        r"\bottomrule",
        r"\end{tabular}"
    ])

    reports[f"CC_{mode}.tex"] = "\n".join(lines) + "\n"


OUT.mkdir(parents=True, exist_ok=False)

for filename, content in reports.items():

    path = OUT / filename
    path.write_text(content)

    print("Written:", path)

print("\n=== CEPA LATEX GENERATION COMPLETE ===")
print(f"PASS: {len(identity)} comparison units")
print(f"PASS: {len(families)} protein families")
print("PASS: identity/coverage candidate pairing verified")
