
#!/usr/bin/env python3

"""CEPA v0.5 — Project-independent C&C tables."""

import argparse
import csv
from pathlib import Path


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, fields, rows):
    with path.open("x") as f:
        w = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--project", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    project = args.project.resolve()
    output = args.output.resolve()

    require(
        not output.is_relative_to(project),
        "Output must be outside the input project"
    )

    config = project / "config"
    audit = output / "audit"
    tables = output / "tables"

    require(not tables.exists(), "Tables directory already exists")

    taxa = read(config / "taxa.tsv")
    manifest = read(config / "core_manifest.tsv")
    mapping = read(config / "core_sequence_map.tsv")

    order = [
        r["Taxon_key"]
        for r in read(config / "taxon_order.tsv")
    ]

    families = [r["Family"] for r in manifest]
    taxon_keys = {r["Taxon_key"] for r in taxa}

    require(
        len(taxon_keys) == len(taxa),
        "Duplicate taxon keys"
    )

    require(
        len(order) == len(taxa) and set(order) == taxon_keys,
        "Invalid taxonomic ordering"
    )

    require(
        len(families) == len(set(families)),
        "Duplicate protein families"
    )

    lookup = {
        (r["Family"], r["Sequence_ID"]): r
        for r in mapping
    }

    require(len(lookup) == len(mapping), "Duplicate mappings")

    metrics = []
    used = set()
    targets = set()

    for family in families:

        path = audit / f"{family}_core_identity.tsv"

        for r in read(path):

            source = (family, r["Species"])

            require(source not in used, f"Duplicate record: {source}")
            require(source in lookup, f"Missing mapping: {source}")

            used.add(source)
            m = lookup[source]

            require(
                m["Taxon_key"] in taxon_keys,
                f"Unknown taxon: {m['Taxon_key']}"
            )

            target = (
                family,
                m["Taxon_key"],
                m["Candidate"]
            )

            require(target not in targets, f"Duplicate target: {target}")
            targets.add(target)

            metrics.append({
                "Family": family,
                "Taxon_key": m["Taxon_key"],
                "Candidate": m["Candidate"],
                "Sequence_ID": r["Species"],
                "Core_length": r["Core_length"],
                "Identical": r["Identical"],
                "Identity_pct": r["Identity_pct"],
                "Coverage_pct": r["Coverage_pct"],
                "Insertions": r["Insertions"],
                "Deletions": r["Deletions"]
            })

    require(used == set(lookup), "Unused sequence mappings")
    require(bool(metrics), "No sequence records")

    tables.mkdir(parents=True, exist_ok=False)

    write(
        tables / "core_metrics.tsv",
        list(metrics[0]),
        metrics
    )

    for field, filename in [
        ("Identity_pct", "CC_core_identity.tsv"),
        ("Coverage_pct", "CC_core_coverage.tsv")
    ]:

        rows = []

        for taxon in order:

            row = {"Taxon": taxon}

            for family in families:

                records = [
                    r for r in metrics
                    if r["Taxon_key"] == taxon
                    and r["Family"] == family
                ]

                values = [
                    f'{r["Candidate"]}:{r[field]}'
                    if r["Candidate"] else r[field]
                    for r in records
                ]

                row[family] = " / ".join(values) if values else "NA"

            rows.append(row)

        write(
            tables / filename,
            ["Taxon"] + families,
            rows
        )

        print("Written:", filename)

    print("\n=== CEPA TABLE GENERATION COMPLETE ===")
    print(f"PASS: {len(metrics)} source records")
    print(f"PASS: {len(order)} comparison units")
    print(f"PASS: {len(families)} protein families")


if __name__ == "__main__":
    main()
