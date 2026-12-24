# CEPA Scientific Methodology

Comparative Evolutionary Protein Analyzer  
Ronin Institute of Molecular Biology (RIMB)

## 1. Purpose

CEPA provides a standardised framework for comparing
protein sequence identity and coverage across multiple
protein families and taxonomic comparison units.

The application was developed within the IBAM research
project to examine the conservation patterns of C12orf29
relative to established nucleic acid ligase families.

CEPA is a descriptive comparative analysis tool.
It does not independently assign molecular function.

## 2. Input sequence alignments

Each protein family is represented by a precomputed
multiple sequence alignment in FASTA format.

The researcher is responsible for:

- Identification and selection of candidate sequences.
- Assessment of homology and orthology.
- Selection of alignment methodology.
- Evaluation of alignment quality.
- Selection of biologically appropriate reference sequences.
- Definition and justification of reference intervals.

CEPA evaluates the supplied alignment. It does not
generate or optimise the alignment itself.

## 3. Reference-based residue coordinates

Each protein family is assigned an explicit reference
sequence.

Reference residue positions are numbered sequentially
from 1, excluding alignment gaps.

The defined core is specified using inclusive,
one-based reference residue coordinates:

    Start ... End

The length of the reference interval is:

    N = End - Start + 1

Reference coordinates must not be confused with alignment
column indices.

CEPA identifies the alignment columns corresponding to
the specified reference residues.

## 4. Reference-normalised sequence identity

Let:

- N = number of residues in the reference interval.
- I = number of identical canonical amino acids.
- D = number of target gaps at reference residue positions.

Reference-normalised identity is calculated as:

    Identity (%) = 100 * I / N

The denominator is the complete reference interval,
rather than the number of aligned non-gap target residues.

Consequently, deletions within the reference interval
reduce the maximum possible sequence identity.

Only exact matches between the 20 canonical amino acids
are counted as identities:

    ACDEFGHIKLMNPQRSTVWY

Sequences are converted to uppercase for numerical
comparison.

Ambiguous or noncanonical symbols do not contribute
to the identical residue count.

## 5. Reference-normalised sequence coverage

Coverage is calculated as:

    Coverage (%) = 100 * (N - D) / N

Coverage describes the proportion of reference residue
positions occupied by a non-gap target character.

Coverage is not a measurement of sequence identity.

A sequence can exhibit complete reference coverage
while having relatively low sequence identity.

Non-gap ambiguous characters contribute to coverage
but not to canonical amino acid identity.

Insertions relative to the reference do not increase
reference-normalised coverage above 100%.

## 6. Insertions and deletions

A deletion is defined operationally as a target alignment
gap at a residue position within the reference interval.

An insertion is defined operationally as a non-gap
target character in a reference-gap column located
between the start and end residues of the reference
interval.

Insertions are counted as residues, not as contiguous
insertion events.

Reference-terminal overhangs outside the selected
interval are excluded from insertion counting.

These definitions describe differences relative to the
selected reference alignment. They do not establish
the historical direction of evolutionary change.

## 7. Defined-core and full-length analysis

For each configured protein family, CEPA calculates
two analytical datasets:

### Defined core

The reference interval specified by the researcher
in the project manifest.

### Full length

The complete ungapped reference sequence, extending
from residue 1 to the final reference residue.

Full-length analysis remains reference-normalised.
It is not necessarily a measurement spanning every
residue of the target sequence.

Target regions extending beyond the reference termini
are not included in the reference-length denominator.

Defined-core and full-length analyses allow the researcher
to investigate how the selected interval influences
comparative conservation profiles.

## 8. Worked example

Consider the following synthetic alignment:

    Reference: AK-LGWT
    Target A:  AKSL-WT
    Target B:  AV-LGWT

For reference residues 2-5, the defined core is:

    KLGW

Target A contains three identical residues, one deletion
and one internal insertion.

    Reference core length = 4
    Identical residues    = 3
    Deletions             = 1
    Insertions            = 1

    Identity = 100 * 3 / 4 = 75%
    Coverage = 100 * 3 / 4 = 75%

Target B contains three identical residues, one
substitution and no deletions or insertions.

    Identity = 100 * 3 / 4 = 75%
    Coverage = 100 * 4 / 4 = 100%

The two targets therefore have identical reference-
normalised sequence identities but different coverage.

This example forms part of CEPA's independent synthetic
validation dataset.

## 9. Numerical precision

The underlying numerical audit tables report identity
and coverage percentages to two decimal places.

Presentation tables display percentages to one decimal
place.

Presentation rounding must not be confused with
additional numerical precision or a measure of
scientific uncertainty.

## 10. Taxonomic comparison units

Individual sequence identifiers are mapped explicitly
to configured taxonomic comparison units.

A comparison unit may represent:

- A species.
- A particular assembly.
- A defined organism or lineage.
- Another researcher-defined comparison entity.

Multiple candidate sequences can be assigned to the
same comparison unit using distinct candidate labels.

CEPA retains these candidates separately rather than
automatically averaging their conservation values or
selecting one as the preferred orthologue.

Candidate selection remains a scientific decision.

## 11. Missing observations

A missing numerical result is represented as NA in
the underlying comparative tables and generally as
a dash in the presentation tables.

Missing observations are not interpreted as zero
sequence identity or zero sequence coverage.

A missing observation may reflect biological absence,
incomplete sequence data, insufficient database coverage,
candidate rejection or differences in the sampling strategy.

CEPA does not distinguish these possibilities
automatically.

## 12. Graphical representation

Comparative conservation profiles display identity
or coverage across configured comparison units.

The researcher can select:

- Protein families.
- Identity or coverage.
- Defined-core or full-length reference intervals.

Missing observations produce gaps in the profiles.

Multiple candidates are displayed as separate
observations rather than collapsed into an average.

The horizontal axis represents categorical comparison
unit order.

Connecting lines are visual guides only.

They do not represent:

- Phylogenetic branches.
- Evolutionary time.
- Ancestral sequence states.
- Continuous evolutionary trajectories.
- Measured evolutionary rates.

## 13. Operation Ligase example

The original scientific example comprises seven
protein families:

- IBAM
- LIG1
- LIG3
- LIG4
- RTCB
- RNL5
- RNL2

The project contains 92 sequence records across
22 comparison units.

Each family has an explicitly defined reference
sequence and core interval.

Core definitions need not have equivalent biological
properties across all families.

For example, the human IBAM reference interval
encompasses its entire 325-residue sequence, whereas
the LIG1 defined core is a selected 650-residue interval.

Differences in conservation between these intervals
must therefore be interpreted in the context of their
biological composition and selection criteria.

Different protein families may also use references
from different organisms.

## 14. Specialised RNL2 audit

Operation Ligase includes an additional specialised
RNL2 audit using two reference sequences.

This audit preserves the historical comparison against
the Hydra vulgaris and bacteriophage T4 reference
intervals.

It is supplied separately from the generic five-stage
CEPA pipeline.

Its inclusion preserves the provenance of a specialised
analysis without making its biological assumptions
mandatory for unrelated CEPA projects.

## 15. Numerical provenance and reproducibility

CEPA retains family-specific numerical audit tables
alongside the consolidated comparative results.

Interactive reports provide access to the underlying
sequence comparisons and calculation details.

An optional expected-output SHA-256 manifest allows
generated results to be compared against a known baseline.

Matching fingerprints establish byte-level agreement
with the fingerprinted files.

They do not independently establish that the original
biological assumptions or baseline results are correct.

The regression suite supplements fingerprint comparison
with independently calculated synthetic expectations.

## 16. Validation

The CEPA v0.5 release candidate has passed:

- Twenty Operation Ligase expected-output fingerprints.
- Two specialised RNL2 expected-output fingerprints.
- Sixty independent synthetic numerical comparisons.
- Missing-observation and multiple-candidate checks.
- Configured taxonomic ordering checks.
- Nine negative-path tests covering malformed inputs
  and existing output directories.

The complete analytical regression suite has been
executed successfully on Ubuntu and Fedora 44.

The GUI-driven Operation Ligase workflow has also
reproduced the twenty fingerprinted expected outputs
on both Linux distributions.

Validation covers the supplied test cases. It does not
guarantee correctness for every conceivable dataset.

## 17. Scientific limitations

CEPA reports descriptive conservation and coverage
statistics conditional on the supplied alignments,
references, comparison units and reference intervals.

These statistics should not be interpreted independently
of alignment quality, sequence ascertainment, evolutionary
relationships and taxonomic sampling.

CEPA does not directly estimate:

- Evolutionary substitution rates.
- Selection coefficients.
- Phylogenetic branch lengths.
- Molecular function.
- Statistical significance of functional hypotheses.

Differences in conservation patterns may support or
challenge aspects of a biological hypothesis, but
do not independently establish molecular function.

## 18. Scientific design philosophy

The purpose of CEPA is to make comparative sequence
analysis explicit, inspectable and reproducible.

Scientific assumptions remain visible in the project
configuration rather than being concealed within the
analytical implementation.

The interpretation and biological justification of
those assumptions remain the responsibility of the
researcher.

