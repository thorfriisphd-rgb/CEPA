# CEPA Project Configuration Guide

Comparative Evolutionary Protein Analyzer  
Ronin Institute of Molecular Biology (RIMB)

## 1. Overview

CEPA separates its analytical implementation from the
scientific configuration of individual projects.

A researcher can analyse a new protein cohort without
modifying CEPA's Python source code.

Each project supplies its own sequence alignments,
reference definitions, taxonomic comparison units and
sequence identifier mappings.

## 2. Project directory architecture

A minimal project contains:

    My_project/
    ├── alignments/
    │   ├── FAMILY_A.fasta
    │   └── FAMILY_B.fasta
    └── config/
        ├── core_manifest.tsv
        ├── core_sequence_map.tsv
        ├── taxa.tsv
        └── taxon_order.tsv

Optional presentation configuration files:

    config/family_labels.tsv
    config/taxon_labels.tsv

A project may additionally supply historical results
and expected-output fingerprints for validation.

The supplied Synthetic_control example illustrates a
minimal independent project.

Operation_Ligase illustrates a larger scientific project
with presentation configuration and historical baselines.

## 3. Configuration file conventions

All configuration files use tab-separated values (TSV).

Important conventions:

- Include the specified header row.
- Use exact, case-sensitive column names.
- Use actual tab characters as field separators.
- Preserve required empty fields.
- Use unique and consistent identifiers.
- UTF-8 text encoding is recommended.
- Use simple filename-safe protein family identifiers.
- Keep alignment filenames relative to alignments/.

Identifiers are analytical keys and should not be
confused with presentation labels.

## 4. core_manifest.tsv

Required.

This is the principal project manifest.

It defines the protein families, source alignments,
reference sequences and reference intervals.

### Required columns

| Column | Description |
|--------|-------------|
| Family | Unique protein family identifier |
| Alignment | FASTA alignment path relative to alignments/ |
| Reference | Exact identifier of the reference sequence |
| Start | First reference residue in the defined core |
| End | Final reference residue in the defined core |

### Optional column

| Column | Description |
|--------|-------------|
| Legacy_results | Historical results path relative to baseline/results/ |

Historical results are optional provenance material.
They are not required for a new project.

### Example

The supplied Synthetic_control manifest contains:

```tsv
Family	Alignment	Reference	Start	End
ALPHA	ALPHA.fasta	alpha_ref	2	5
BETA	BETA.fasta	beta_ref	2	5
```

This defines two protein families, each with a
four-residue reference core.

### Validation requirements

- Family identifiers must be unique.
- Every alignment file must exist.
- Every reference must occur exactly once in its alignment.
- Sequence identifiers must be unique within an alignment.
- Reference intervals must be valid within the ungapped
  reference sequence.

Reference coordinates are one-based and inclusive.

CEPA calculates the full-length reference interval
automatically from the ungapped reference sequence.

## 5. taxa.tsv

Required.

Defines the taxonomic comparison units available
within a project.

### Columns

| Column | Description |
|--------|-------------|
| Taxon_key | Unique analytical identifier |
| Organism | Human-readable organism or comparison-unit name |
| Taxid | Taxonomy identifier, when available |
| Selected_assembly | Assembly accession, when applicable |

Taxid and Selected_assembly are provenance metadata.
These fields may be empty when the information is
unavailable or not applicable.

### Example

```tsv
Taxon_key	Organism	Taxid	Selected_assembly
Strigamia_maritima	Strigamia maritima	126957	GCA_000239455.1
Saccoglossus_kowalevskii	Saccoglossus kowalevskii	10224	GCF_978046115.1
```

A Taxon_key must be unique.

Distinct assemblies or biological comparison units
may be represented using different Taxon_key values,
even when the organism names are related.

CEPA does not independently verify taxonomy identifiers
or assembly accessions against external databases.

## 6. core_sequence_map.tsv

Required.

This file provides an explicit correspondence between
alignment sequence identifiers and taxonomic
comparison units.

### Columns

| Column | Description |
|--------|-------------|
| Family | Protein family identifier |
| Sequence_ID | Exact FASTA sequence identifier |
| Taxon_key | Comparison unit defined in taxa.tsv |
| Candidate | Optional distinct candidate identifier |

### Example

```tsv
Family	Sequence_ID	Taxon_key	Candidate
ALPHA	alpha_ref	Unit_ref	
ALPHA	alpha_A	Unit_dual	A
ALPHA	alpha_B	Unit_dual	B
BETA	beta_ref	Unit_beta	
BETA	beta_other	Unit_ref	
```

Every alignment sequence must have an appropriate
family-specific mapping.

A FASTA identifier is the sequence identifier parsed
from the FASTA header, normally the first token
following the greater-than symbol.

The complete descriptive FASTA header should not be
substituted for the identifier.

### Multiple candidates

When more than one sequence represents the same
protein family and comparison unit, distinguish the
sequences using Candidate labels.

For example:

    A
    B

A blank Candidate field represents an unlabelled
sequence.

Multiple candidates remain separate throughout the
analysis and reporting process.

CEPA does not automatically determine which candidate
is the preferred biological representative.

### Validation requirements

Duplicate sequence mappings are invalid.

Every mapped Taxon_key must correspond to a defined
comparison unit.

Unmapped alignment sequences are invalid.

Use distinct candidate labels to avoid ambiguous
representation of multiple family-specific sequences.

## 7. taxon_order.tsv

Required.

Defines the order of taxonomic comparison units
in comparative tables and graphical profiles.

### Column

| Column | Description |
|--------|-------------|
| Taxon_key | Comparison-unit identifier |

### Example

```tsv
Taxon_key
Unit_beta
Unit_ref
Unit_dual
Unit_empty
```

The file must contain each configured comparison unit
exactly once.

The ordering is determined by the researcher.

Taxonomic ordering is a presentation decision.
It does not constitute an inferred phylogeny or
a quantitative evolutionary-distance scale.

A comparison unit may be retained in the ordering
even if no validated sequences are available for it.

## 8. family_labels.tsv

Optional.

Provides human-readable labels for protein families.

### Columns

| Column | Description |
|--------|-------------|
| Family | Existing protein family identifier |
| Label | Preferred presentation label |

### Operation Ligase example

```tsv
Family	Label
RTCB	RtcB
RNL5	Rnl5
RNL2	Rnl2
```

Family labels affect presentation rather than
analytical identifiers.

If no corresponding label is supplied, the family
identifier is used.

This file is not required for a minimal project.

## 9. taxon_labels.tsv

Optional.

Provides specialised presentation labels for
taxonomic comparison units.

### Columns

| Column | Description |
|--------|-------------|
| Taxon_key | Existing comparison-unit identifier |
| Style | Presentation style |
| Label | Primary display label |
| Detail | Optional secondary display detail |

### Operation Ligase example

```tsv
Taxon_key	Style	Label	Detail
T4_Rnl2	plain	Bacteriophage T4	
Pacearchaeota_GCA_026016245.1	stacked	Pacearchaeota	GCA_026016245.1
Pacearchaeota_ARS10	stacked	Pacearchaeota	ARS10
```

The plain style supplies a simple display label.

The stacked style supplies a primary label and
secondary detail suitable for multi-line table
presentation.

Presentation may differ between HTML, graphical
and LaTeX output.

Comparison units without a specialised label use
the default presentation formatting.

## 10. Alignment files

Alignment files are supplied in aligned FASTA format.

For example:

```fasta
>alpha_ref
AK-LGWT
>alpha_A
AKSL-WT
>alpha_B
AV-LGWT
```

All sequences within an alignment must have the
same alignment length.

Use hyphens to represent alignment gaps.

Protein family alignments may be stored directly
under alignments/ or in project-specific subdirectories.

An alignment path in core_manifest.tsv must match
the corresponding project-relative alignment filename.

## 11. Historical baselines

The original Operation Ligase project includes:

    baseline/
    ├── results/
    ├── expected/
    │   ├── audit/
    │   ├── tables/
    │   ├── latex/
    │   └── SHA256SUMS
    └── specialised/

These files preserve historical analytical results
and expected-output fingerprints.

They are not required for routine analysis of
new scientific projects.

A supplied expected-output baseline must correspond
to the particular project configuration and input
alignments being analysed.

Do not reuse the Operation Ligase fingerprints
for unrelated projects.

A matching fingerprint establishes byte-level
reproduction of the corresponding expected file.

It does not establish the scientific correctness
of the expected result.

New baselines should be established from independently
reviewed results, not treated as evidence of correctness
simply because they were generated by CEPA.

## 12. Running a new project

From the CEPA application directory:

    python run_pipeline.py \
        --project /path/to/My_project \
        --output output/My_project

The specified output directory must not already exist.

For a subsequent analysis, choose a different output
directory or explicitly archive the earlier results.

CEPA does not silently overwrite an existing
output directory.

A failed analysis may leave intermediate output files.

Only successful pipeline completion, accompanied by
the appropriate validation checks, should be treated
as a completed analytical run.

## 13. Running without an expected-output baseline

New projects do not require historical fingerprints.

CEPA performs alignment-derived metric checks and
table consistency checks when generating reports.

When no expected-output baseline is supplied,
the reports explicitly identify that condition.

Internal consistency verification and historical
regression verification are distinct forms of QC.

## 14. Constructing a new project

The recommended workflow is:

1. Define the scientific comparison.
2. Identify and curate candidate protein sequences.
3. Generate and inspect the multiple sequence alignments.
4. Create the project alignment directory.
5. Define each family in core_manifest.tsv.
6. Define the comparison units in taxa.tsv.
7. Map every alignment sequence in core_sequence_map.tsv.
8. Specify the comparison order in taxon_order.tsv.
9. Add optional presentation labels if required.
10. Run the analytical pipeline.
11. Inspect the numerical audit files and HTML reports.
12. Evaluate the scientific interpretation.
13. Establish an expected-output baseline if justified.

The configuration files should be retained alongside
the corresponding input alignments to preserve
scientific provenance.

## 15. Project independence

CEPA does not require protein families to correspond
to IBAM or nucleic acid ligases.

The Operation Ligase project provides the original
scientific application of the software.

The Synthetic_control project demonstrates operation
with different protein families, reference sequences
and comparison units.

A new project should be configured through its own
input alignments and TSV files.

Modification of the analytical source code should
not be necessary for datasets within CEPA's
supported scope.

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
