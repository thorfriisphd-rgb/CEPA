
#!/usr/bin/env python3

"""CEPA v0.5 — Project-independent pipeline."""

import argparse
import subprocess
import sys
from pathlib import Path
from datetime import datetime

ROOT = Path(__file__).resolve().parent
SCRIPTS = ROOT / "scripts"

parser = argparse.ArgumentParser(description=__doc__)

parser.add_argument("--project", required=True, type=Path)
parser.add_argument(
    "--output",
    type=Path,
    help="Output directory (default: output/PROJECT_TIMESTAMP)"
)

parser.add_argument("--verify-only", action="store_true")

args = parser.parse_args()

project = args.project.resolve()

if args.verify_only and args.output is None:
    parser.error("--verify-only requires --output")

if args.output is None:
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    output = ROOT / "output" / f"{project.name}_{timestamp}"
else:
    output = args.output.resolve()

if args.verify_only:
    baseline = project / "baseline/expected/SHA256SUMS"

    if not baseline.is_file():
        raise SystemExit("ERROR: No expected-output baseline supplied")

    if not output.is_dir():
        raise SystemExit("ERROR: Output directory not found")

    subprocess.run(
        ["sha256sum", "-c", str(baseline)],
        cwd=output,
        check=True
    )

    print("PASS: Expected-output baseline verified")
    sys.exit(0)

if output.exists():
    raise SystemExit(f"ERROR: Output already exists: {output}")

if output.is_relative_to(project):
    raise SystemExit("ERROR: Output must be outside input project")

stages = [
    ("Core and full-length analysis", "run_analysis.py"),
    ("Conservation and coverage tables", "build_core_tables.py"),
    ("LaTeX publication tables", "build_latex_tables.py"),
    ("Interactive HTML report", "build_html_report.py"),
    ("Comparative conservation profiles", "build_graphical_report.py")
]

print("=== CEPA v0.5 PIPELINE ===", flush=True)
print(f"Started: {datetime.now().isoformat()}", flush=True)
print(f"Project: {project}", flush=True)
print(f"Output: {output}", flush=True)

for n, (label, script) in enumerate(stages, 1):

    print(f"\n[{n}/{len(stages)}] {label}", flush=True)

    subprocess.run([
        sys.executable,
        "-u",
        str(SCRIPTS / script),
        "--project", str(project),
        "--output", str(output)
    ], check=True)

    print(f"PASS: {label}", flush=True)

print("\n=== CEPA v0.5 PIPELINE COMPLETE ===")
print(f"PASS: {len(stages)} stages completed")
print(f"Finished: {datetime.now().isoformat()}")
