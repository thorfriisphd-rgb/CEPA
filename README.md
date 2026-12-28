# CEPA — Comparative Evolutionary Protein Analyzer

**Version 0.5 — Beta release candidate**

Developed by Thor Einar Friis  
Independent researcher, Ronin Institute of Molecular Biology (RIMB), Norway


## CEPA pipeline architecture

![CEPA comparative protein analysis pipeline](docs/images/CEPA_pipeline.png)

*Conceptual overview of the five-stage CEPA workflow, from aligned
protein sequences and project configuration to comparative
conservation and coverage analysis, publication tables and
interactive reports.*

## Overview

CEPA is a GNU/Linux-native scientific application for
comparative analysis of protein sequence conservation
and coverage across protein families and taxonomic cohorts.

The application was developed as part of the ongoing
IBAM (In Between Actin and Myosin) research project,
investigating the evolutionary distribution and proposed
molecular function of C12orf29.

CEPA is designed around scientific transparency,
reproducibility and explicit numerical provenance.

## Scope

CEPA accepts precomputed protein multiple sequence
alignments in FASTA format.

It does not perform sequence discovery, orthologue
identification, database searches or multiple sequence
alignment generation.

Those tasks remain the responsibility of the researcher
and established bioinformatics tools.

## Features

- User-defined protein families and taxonomic cohorts.
- Explicit reference sequences and reference intervals.
- Core and full-length sequence analysis.
- Reference-normalised identity and coverage.
- Insertion and deletion counts.
- Explicit handling of multiple sequence candidates.
- Comparative conservation and coverage tables.
- Interactive HTML result inspection.
- Interactive graphical conservation profiles.
- SVG and TSV graphical exports.
- Publication-ready LaTeX table fragments.
- Optional Gambas desktop interface.
- SHA-256 expected-output verification.
- Automated regression and failure-mode testing.

## System requirements

The analytical engine requires:

- GNU/Linux
- Python 3
- Biopython 1.86
- GNU coreutils

Optional dependencies:

- Gambas 3 for the desktop interface
- A modern web browser for interactive reports
- xdg-open for opening reports from the desktop interface
- TeX Live for compiling LaTeX output into PDF

The analytical engine does not require Gambas or TeX Live.

CEPA has been tested on:

| Platform | Python | Biopython | Gambas |
|----------|--------|-----------|--------|
| Ubuntu | 3.12.2 | 1.86 | 3.19.0 |
| Fedora 44 KDE | 3.13.9 | 1.86 | 3.21.6 |

Both X11 and Wayland desktop environments have been tested.

## Python environment

From the CEPA repository directory:

    python3 -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt

## Quick start

Run the supplied Operation Ligase example:

    python run_pipeline.py \
        --project examples/Operation_Ligase \
        --output output/Operation_Ligase

The output directory must not already exist.

Open the interactive report:

    xdg-open output/Operation_Ligase/html/index.html

The conservation profiles are accessible from the report.

## Independent synthetic example

A small artificial dataset is included to demonstrate
operation independently of the original IBAM dataset.

    python run_pipeline.py \
        --project examples/Synthetic_control \
        --output output/Synthetic_control

This example includes two protein families, four comparison
units, multiple candidates and missing observations.

## Desktop interface

The Gambas interface provides a graphical frontend to
the same analytical pipeline used by the command-line
application.

The required Gambas components are:

- gb.image
- gb.gui.qt
- gb.form

The compiler, archiver and runtime must be available:

    command -v gbc3 gba3 gbr3

On Fedora 44, the following packages were used:

    sudo dnf install \
        gambas3-dev-tools \
        gambas3-runtime \
        gambas3-gb-image \
        gambas3-gb-form \
        gambas3-gb-qt6 \
        gambas3-gb-qt6-wayland

Build the GUI locally:

    bash gui/build_gui.sh

Launch it with a project and a new output directory:

    CEPA_PYTHON="$PWD/.venv/bin/python" \
    bash gui/launch_gui.sh \
        examples/Operation_Ligase \
        output/Operation_Ligase_GUI

Under Fedora KDE/Wayland, the browser may need to be
opened manually if automatic report launching fails.

## Pipeline architecture

CEPA consists of five analytical and reporting stages:

1. Core and full-length sequence analysis.
2. Comparative conservation and coverage tables.
3. LaTeX table generation.
4. Interactive HTML report generation.
5. Interactive conservation profile generation.

The command-line and desktop interfaces use the same
Python analytical engine.

## Directory architecture

    CEPA/
    ├── run_pipeline.py
    ├── requirements.txt
    ├── scripts/
    ├── examples/
    │   ├── Operation_Ligase/
    │   └── Synthetic_control/
    ├── gui/
    ├── tests/
    ├── docs/
    └── output/

Application source code is separated from scientific project
configuration, input alignments and generated results.

Generated output is excluded from version control.

## Analytical output

Each successfully completed project produces:

    output/PROJECT_NAME/
    ├── audit/
    ├── tables/
    │   ├── CC_core_identity.tsv
    │   ├── CC_core_coverage.tsv
    │   └── core_metrics.tsv
    ├── latex/
    │   ├── CC_combined.tex
    │   ├── CC_identity.tex
    │   └── CC_coverage.tex
    └── html/
        ├── index.html
        └── profiles.html

The audit directory contains family-specific numerical
results for both defined-core and full-length analyses.

The HTML result inspector provides access to numerical
provenance and the underlying sequence alignment.

## LaTeX integration

CEPA produces LaTeX table fragments rather than complete
manuscripts.

Include the appropriate fragment in a LaTeX document
using the booktabs package:

```latex
\usepackage{booktabs}
```

For example:

```latex
\input{CC_combined.tex}
```

PDF compilation is optional and is not performed by the
analytical pipeline.

## Reproducibility and validation

Run the automated regression suite:

    python tests/run_regression.py

The suite verifies:

- 20 expected-output fingerprints from Operation Ligase.
- Two specialised dual-reference RNL2 fingerprints.
- 60 independently calculated synthetic numerical values.
- Handling of missing observations.
- Handling of multiple candidates.
- Configured taxonomic ordering.
- HTML report generation.

Run the negative-path test suite:

    python tests/run_failure_tests.py

Nine malformed-input and output-conflict scenarios are
tested to verify that invalid analyses fail rather than
being reported as successful.

Test outputs are retained in uniquely named directories
under output/.

Failed pipeline runs may contain partial intermediate
files. Such files must not be treated as validated results.

## Scientific interpretation

CEPA provides descriptive, reference-normalised sequence
comparisons.

Identity and coverage depend on:

- The selected reference sequence.
- The specified reference interval.
- Input sequence and alignment quality.
- The composition of the taxonomic cohort.

Missing observations must not automatically be interpreted
as biological gene absence.

Conservation profiles use categorical taxonomic ordering,
not evolutionary time or phylogenetic distance.

Sequence conservation alone does not establish orthology,
molecular function, evolutionary rate or selective constraint.

## Further documentation

- [Scientific methodology](docs/METHODOLOGY.md)
- [Project configuration](docs/PROJECT_CONFIGURATION.md)

## Development philosophy

CEPA was developed to address a specific scientific
question arising from the IBAM project.

Generalisation of the implementation allows additional
researchers to apply the same analytical framework to
their own curated protein cohorts without modifying the
Python source code.

All analytical stages are intended to remain inspectable,
locally executable and reproducible.


## License

CEPA software and associated documentation are distributed
under the MIT License.

See [LICENSE](LICENSE) for details.

## Citation

Please cite CEPA when using the application in scientific
research. Citation metadata is provided in
[CITATION.cff](CITATION.cff).

### Automatic output directory naming

For a new analysis, `--output` is optional. For example:

```bash
python run_pipeline.py --project examples/Synthetic_control
```

CEPA automatically creates an output directory under the
application's `output/` directory using the convention:

```text
PROJECT_YYYYMMDD_HHMMSS
```

Timestamps use local time. Explicit output paths remain supported.
Existing output directories are never overwritten.

The desktop GUI also supports automatic timestamped output paths.
Clear the output field to restore automatic naming after entering
a custom path. The completed output path is retained for report
viewing and baseline verification.

The `--verify-only` option requires an explicit `--output` path
identifying an existing analysis.
