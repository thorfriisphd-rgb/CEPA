#!/usr/bin/env python3
"""CEPA v0.5 — portable interactive C&C report."""
import argparse
import csv
from decimal import Decimal, ROUND_HALF_UP
import hashlib
import html
import json
import os
from pathlib import Path
import re
from urllib.parse import quote
from Bio import AlignIO

def require(condition, message):
    if not condition:
        raise ValueError(message)

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--project", required=True, type=Path)
parser.add_argument("--output", required=True, type=Path)
args = parser.parse_args()
PROJECT = args.project.resolve()
OUTPUT = args.output.resolve()
require(not OUTPUT.is_relative_to(PROJECT), "Output must be outside the input project")
CONFIG = PROJECT / "config"
TABLES = OUTPUT / "tables"
AUDIT = OUTPUT / "audit"
OUT = OUTPUT / "html"

def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        require(reader.fieldnames and len(reader.fieldnames) == len(set(reader.fieldnames)),
                f"Invalid TSV headers: {path}")
        rows = list(reader)
    require(all(None not in row and None not in row.values() for row in rows),
            f"Malformed TSV: {path}")
    return rows

def unique(rows, fields):
    index = {}
    for r in rows:
        key = tuple(r[f] for f in fields)
        require(key not in index, f"Duplicate record: {key}")
        index[key] = r
    return index

def contained(parent, filename):
    parent = parent.resolve()
    p = (parent / filename).resolve()
    require(p.is_relative_to(parent), f"Path escapes directory: {filename}")
    return p

def esc(value):
    return html.escape(str(value), quote=True)

def display_pct(value):
    return str(Decimal(value).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))

def link(path):
    require(path.is_file(), f"Missing source file: {path}")
    return quote(os.path.relpath(path, OUT), safe="/")

# An example may provide a fixed reference fingerprint manifest; new projects
# need not have a previous run. Do not claim a baseline pass if absent.
baseline_manifest = PROJECT / "baseline/expected/SHA256SUMS"
status = "Alignment-derived metrics and table consistency verified. No expected-output baseline supplied."
if baseline_manifest.is_file():
    entries = baseline_manifest.read_text().splitlines()
    require(bool(entries), "Empty expected-output checksum manifest")
    seen_paths = set()
    for line in entries:
        m = re.fullmatch(r"([0-9a-fA-F]{64}) [ *](.+)", line)
        require(m is not None, f"Invalid expected-output manifest line: {line}")
        digest, filename = m.groups()
        path = contained(OUTPUT, filename)
        require(path not in seen_paths, f"Duplicate manifest path: {filename}")
        seen_paths.add(path)
        with path.open("rb") as f:
            actual = hashlib.file_digest(f, "sha256").hexdigest()
        require(actual == digest.lower(), f"Baseline fingerprint mismatch: {filename}")
    status = (f"Expected-output fingerprint verification passed ({len(entries)} files); "
              "alignment-derived metrics and table consistency verified.")

metrics = read(TABLES / "core_metrics.tsv")
table = read(TABLES / "CC_core_identity.tsv")
coverage = read(TABLES / "CC_core_coverage.tsv")
manifest = {k[0]: r for k, r in unique(read(CONFIG / "core_manifest.tsv"), ["Family"]).items()}
families = list(manifest)
require(bool(families) and bool(table) and bool(metrics), "Empty family, taxon or metrics dataset")
require(all(re.fullmatch(r"[A-Za-z0-9_-]+", f) for f in families), "Invalid family name")
taxa = [r["Taxon"] for r in table]
require(len(taxa) == len(set(taxa)), "Duplicate table taxon")
require(taxa == [r["Taxon"] for r in coverage], "Taxon order mismatch")
require(all(list(r) == ["Taxon"] + families for r in table + coverage), "Table columns mismatch")

mapping = unique(read(CONFIG / "core_sequence_map.tsv"), ["Family", "Sequence_ID"])
metric_index = unique(metrics, ["Family", "Sequence_ID"])
require(mapping.keys() == metric_index.keys(), "Mapping and metric keys differ")
groups = {}
candidates = set()
for key, r in metric_index.items():
    require(r["Family"] in manifest and r["Taxon_key"] in taxa, f"Unresolved record: {key}")
    require(all(r[f] == mapping[key][f] for f in ("Taxon_key", "Candidate")), f"Mapping mismatch: {key}")
    candidate = (r["Family"], r["Taxon_key"], r["Candidate"])
    require(candidate not in candidates, f"Duplicate candidate: {candidate}")
    candidates.add(candidate)
    groups.setdefault((r["Taxon_key"], r["Family"]), []).append(r)

for rows, field in [(table, "Identity_pct"), (coverage, "Coverage_pct")]:
    for r in rows:
        for family in families:
            found = groups.get((r["Taxon"], family), [])
            expected = " / ".join((x["Candidate"] + ":" if x["Candidate"] else "") + x[field]
                                  for x in found) or "NA"
            require(r[family] == expected, f"{field} table mismatch: {r['Taxon']}/{family}")

family_labels = {}
taxon_labels = {}
if (CONFIG / "family_labels.tsv").exists():
    family_labels = {k[0]: r["Label"] for k,r in unique(read(CONFIG / "family_labels.tsv"), ["Family"]).items()}
    require(set(family_labels) <= set(families), "Unknown family label")
if (CONFIG / "taxon_labels.tsv").exists():
    taxon_labels = {k[0]: r["Label"] + (" " + r["Detail"] if r["Detail"] else "")
                    for k,r in unique(read(CONFIG / "taxon_labels.tsv"), ["Taxon_key"]).items()}
    require(set(taxon_labels) <= set(taxa), "Unknown taxon label")

fields = ("Core_length", "Identical", "Identity_pct", "Coverage_pct", "Insertions", "Deletions")
alignments = {}
audits = {}
legacy_links = {}
for family, config in manifest.items():
    path = contained(PROJECT / "alignments", config["Alignment"])
    aln = AlignIO.read(path, "fasta")
    seqs = {r.id: str(r.seq).upper() for r in aln}
    require(len(seqs) == len(aln), f"Duplicate alignment sequence IDs: {family}")
    reference = seqs[config["Reference"]]
    positions = [i for i, aa in enumerate(reference) if aa != "-"]
    start, end = int(config["Start"]), int(config["End"])
    require(1 <= start <= end <= len(positions), f"Invalid reference interval: {family}")
    left, right = positions[start - 1], positions[end - 1] + 1
    alignments[family] = seqs, reference[left:right], left, right, path
    audit_path = AUDIT / f"{family}_core_identity.tsv"
    ar = unique(read(audit_path), ["Species"])
    require(set(seqs) == {k[0] for k in ar}
            == {k[1] for k in metric_index if k[0] == family},
            f"Alignment/audit/metrics sequence IDs differ: {family}")
    audits[family] = ar, audit_path
    legacy = config.get("Legacy_results", "")
    legacy_links[family] = ""
    if legacy:
        p = contained(PROJECT / "baseline/results", legacy)
        if p.is_file():
            legacy_links[family] = link(p)

details = []
cells = {}
canonical = "ACDEFGHIKLMNPQRSTVWY"

for r in metrics:
    family = r["Family"]
    config = manifest[family]
    seqs, ref, left, right, path = alignments[family]
    ar, audit_path = audits[family]
    target = seqs[r["Sequence_ID"]][left:right]
    require(len(ref) == len(target), "Alignment length mismatch")
    require(all(Decimal(r[k]) == Decimal(ar[(r["Sequence_ID"],)][k]) for k in fields),
            f"Audit mismatch: {family}/{r['Sequence_ID']}")
    matches = sum(a == b and a in canonical for a, b in zip(ref, target))
    deletions = sum(a != "-" and b == "-" for a, b in zip(ref, target))
    insertions = sum(a == "-" and b != "-" for a, b in zip(ref, target))
    n = len(ref.replace("-", ""))
    calculated = {"Core_length": n, "Identical": matches,
                  "Deletions": deletions, "Insertions": insertions,
                  "Identity_pct": f"{100 * matches / n:.2f}",
                  "Coverage_pct": f"{100 * (n - deletions) / n:.2f}"}
    require(all(Decimal(r[k]) == Decimal(v) for k, v in calculated.items()),
            f"Alignment calculation mismatch: {family}/{r['Sequence_ID']}")
    blocks = []
    for i in range(0, len(ref), 60):
        a, b = ref[i:i+60], target[i:i+60]
        marks = "".join("|" if x == y and x in canonical else " " if "-" in (x, y) else "."
                        for x, y in zip(a, b))
        blocks.append(f"REF    {a}\n       {marks}\nTARGET {b}")
    record = dict(r)
    record.update({"Reference": config["Reference"],
                   "Interval": config["Start"] + "-" + config["End"],
                   "Alignment": link(path), "Audit": link(audit_path),
                   "Baseline": legacy_links[family],
                   "Sequence_view": "\n\n".join(blocks)})
    idx = len(details)
    details.append(record)
    shade = 0.05 + 0.35 * float(r["Identity_pct"]) / 100
    label = f'{r["Candidate"]}: ' if r["Candidate"] else ""
    button = (f'<button data-i="{idx}" style="background:rgba(60,130,180,{shade})">'
              f'{esc(label)}{display_pct(r["Identity_pct"])}'
              f' / {display_pct(r["Coverage_pct"])}</button>')
    cells.setdefault((r["Taxon_key"], family), []).append(button)

rows = []
for r in table:
    taxon = r["Taxon"]
    row = [f'<td class="taxon">{esc(taxon_labels.get(taxon, taxon.replace("_", " ")))}</td>']
    for family in families:
        values = cells.get((taxon, family), [])
        row.append("<td>" + ("".join(values) if values else "&mdash;") + "</td>")
    rows.append("<tr>" + "".join(row) + "</tr>")
headers = "".join(f"<th>{esc(family_labels.get(f, f))}</th>" for f in families)
data = json.dumps(details, ensure_ascii=False).replace("<", "\\u003c")

page = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>CEPA | Comparative Evolutionary Protein Analyzer</title>
<style>
body {
    font-family: system-ui, sans-serif;
    margin: 24px;
    background: #f5f7fa;
    color: #243447;
}

h1 { margin-bottom: 4px; }
p { line-height: 1.5; }

.panel {
    background: white;
    border: 1px solid #d9e1e8;
    border-radius: 10px;
    padding: 18px;
    margin: 16px 0;
}

.scroll { overflow-x: auto; }

table {
    border-collapse: collapse;
    width: 100%;
    font-size: 13px;
}

th, td {
    padding: 6px;
    border-bottom: 1px solid #e6ebf0;
    text-align: center;
}

th {
    background: #243447;
    color: white;
}

.taxon {
    text-align: left;
    white-space: nowrap;
}

button {
    display: block;
    width: 100%;
    border: 0;
    border-radius: 4px;
    padding: 6px;
    margin: 2px 0;
    cursor: pointer;
    color: #162b44;
    white-space: nowrap;
}

button:hover, button:focus {
    outline: 2px solid #3679b0;
}

pre {
    background: #eef2f6;
    padding: 16px;
    overflow: auto;
    font-size: 12px;
    line-height: 1.5;
}

.verified {
    color: #23754a;
    font-weight: bold;
}
</style>
</head>
<body>
<h1>CEPA — Comparative Evolutionary Protein Analyzer</h1>
<p><a href="profiles.html">View comparative conservation profiles</a></p>
<p>Reference-normalised identity / coverage (%).</p>
<p class="verified">__STATUS__</p>

<div class="panel scroll">
<table>
<thead><tr><th>Taxon</th>__HEADERS__</tr></thead>
<tbody>__ROWS__</tbody>
</table>
<p>A dash means no validated numerical result is available.
Click on a numerical cell to inspect its provenance.</p>
</div>

<div class="panel" id="detail">
<h2>Result inspector</h2>
<p>Select a result in the table above.</p>
<p id="summary"></p>
<pre id="calculation" hidden></pre>
<p id="links" hidden>
    <a id="alignment">Source alignment</a> |
    <a id="audit">Numerical audit</a><span id="baseline-wrap" hidden> | <a id="baseline">Reference baseline</a></span>
</p>
<pre id="sequences" hidden></pre>
</div>

<script id="records" type="application/json">__DATA__</script>

<script>
const records = JSON.parse(
    document.getElementById("records").textContent
);

document.querySelectorAll("button[data-i]").forEach(button => {
    button.addEventListener("click", () => {
        const r = records[Number(button.dataset.i)];

        document.getElementById("summary").textContent =
            r.Taxon_key + " — " + r.Family;

        const calc = document.getElementById("calculation");
        const covered = Number(r.Core_length) - Number(r.Deletions);

        calc.textContent = [
            "Reference: " + r.Reference,
            "Target: " + r.Sequence_ID,
            "Reference interval: " + r.Interval,
            "Core length: " + r.Core_length,
            "Identical residues: " + r.Identical,
            "Deletions: " + r.Deletions,
            "Insertions: " + r.Insertions,
            "",
            "Identity = " + r.Identical + " / " +
                r.Core_length + " x 100 = " + r.Identity_pct + "%",
            "Coverage = " + covered + " / " +
                r.Core_length + " x 100 = " + r.Coverage_pct + "%"
        ].join("\n");

        calc.hidden = false;

        document.getElementById("alignment").href = r.Alignment;
        document.getElementById("audit").href = r.Audit;
        const baseline = document.getElementById("baseline");
        baseline.removeAttribute("href");
        if (r.Baseline) baseline.href = r.Baseline;
        document.getElementById("baseline-wrap").hidden = !r.Baseline;
        document.getElementById("links").hidden = false;

        const sequences = document.getElementById("sequences");
        sequences.textContent = r.Sequence_view;
        sequences.hidden = false;

        document.getElementById("detail").scrollIntoView({
            behavior: "smooth"
        });
    });
});
</script>
</body>
</html>
"""

# Substitute once, without recursively interpreting identifiers as placeholders.
parts = {"__HEADERS__": headers, "__ROWS__": "".join(rows),
         "__STATUS__": esc(status), "__DATA__": data}
page = re.sub(r"__HEADERS__|__ROWS__|__STATUS__|__DATA__", lambda m: parts[m.group()], page)
OUT.mkdir(parents=True, exist_ok=True)
report = OUT / "index.html"
report.write_text(page, encoding="utf-8")
print(status)
print(f"PASS: {len(details)} sequence results verified")
print(f"PASS: {len(families)} families")
print(f"PASS: {len(table)} comparison units")
print("Written:", report)
