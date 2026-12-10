# Results and discussion

This document summarizes the current seasonal comparison and the main
interpretation limits. The pipeline provides a reproducible sequence analysis
and a structure mapping; it does not identify antigenic sites or establish
antigenic effects.

## Seasonal drift by HA subunit and secondary structure

Published analyses describe the HA globular head as relatively variable and
the stalk as comparatively conserved. For example,
[Mallajosyula et al. (2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4481277/)
reported greater conservation in the H3 stem than the head, and
[Nachbagauer and Krammer (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5389886/)
review head variability and the stalk's role in fusion. Antibody pressure and
functional constraints are plausible contributors, but this is a general
tendency, not a rule.

To compare regions without treating “head/stalk” as a simple residue boundary,
the 483 modeled chain-A positions are grouped by cleavage-defined subunit and
PDB-annotated secondary structure. HA1 is mature positions 1–327 and HA2 starts
at 328. HA1 is mostly head and HA2 mostly stalk, but neither is an exact
anatomical head/stalk partition. The table gives the share of modeled positions
in each group where at least one sampled sequence has a non-reference amino
acid. The denominator in parentheses is the number of modeled positions in
that group; `n` is the selected sequence count for that season.

| Season | n | HA1 alpha helix (32) | HA1 other (290) | HA2 alpha helix (97) | HA2 other (64) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2016_17 | 6 | 3/32 (9.4%) | 24/290 (8.3%) | 4/97 (4.1%) | 2/64 (3.1%) |
| 2017_18 | 10 | 3/32 (9.4%) | 28/290 (9.7%) | 5/97 (5.2%) | 2/64 (3.1%) |
| 2018_19 | 10 | 6/32 (18.8%) | 25/290 (8.6%) | 5/97 (5.2%) | 3/64 (4.7%) |
| 2019_20 | 10 | 6/32 (18.8%) | 22/290 (7.6%) | 6/97 (6.2%) | 2/64 (3.1%) |
| 2020_21 | 2 | 2/32 (6.2%) | 16/290 (5.5%) | 3/97 (3.1%) | 2/64 (3.1%) |
| 2021_22 | 10 | 2/32 (6.2%) | 20/290 (6.9%) | 4/97 (4.1%) | 3/64 (4.7%) |
| 2022_23 | 10 | 0/32 (0.0%) | 18/290 (6.2%) | 5/97 (5.2%) | 3/64 (4.7%) |
| 2023_24 | 10 | 0/32 (0.0%) | 14/290 (4.8%) | 6/97 (6.2%) | 2/64 (3.1%) |
| 2024_25 | 10 | 2/32 (6.2%) | 17/290 (5.9%) | 2/97 (2.1%) | 2/64 (3.1%) |
| 2025_26 | 10 | 0/32 (0.0%) | 16/290 (5.5%) | 1/97 (1.0%) | 0/64 (0.0%) |

This breakdown does not support a simple claim that all alpha helices are more
conserved: HA1 helices were notably variable in 2018–19 and 2019–20, and HA2
helices are not consistently less variable than other HA2 positions. These are
descriptive proportions from small, selected samples, not statistical tests.
Only six qualifying sequences were available for 2016–17 and two for 2020–21.
The site colors in the all-season protomer figure indicate the first sampled
season in which a site differs from the Missouri reference; they do not show
when a mutation arose or its fitness effect.

The source values are in [`results/variability.csv`](results/variability.csv).
The structure coordinates and helix annotations are in
[`data/structure/structure.cif`](data/structure/structure.cif).

## Pairwise differences between seasons

To measure how much the selected seasonal sequences differ from one another,
all sequence pairs were compared in the existing multiple-sequence alignment.
The analysis includes 88 sequences across ten seasons: six from 2016–17, two
from 2020–21, and ten from each other season. This yields 3,828 sequence pairs.
Every pair has 566 comparable amino acids, with no gaps or terminal coverage
differences in these alignments.

The table gives the mean distance between samples in each consecutive season
pair. For example, 2016–17 versus 2017–18 compares all 6 × 10 = 60 cross-season
pairs; comparisons with 2020–21 have only 20 pairs because only two sequences
were available for that season.

| Consecutive seasons | Sequence pairs | Mean substitutions | Mean identity |
| --- | ---: | ---: | ---: |
| 2016–17 vs 2017–18 | 60 | 8.867 | 98.434% |
| 2017–18 vs 2018–19 | 100 | 8.940 | 98.421% |
| 2018–19 vs 2019–20 | 100 | 11.020 | 98.053% |
| 2019–20 vs 2020–21 | 20 | 9.900 | 98.251% |
| 2020–21 vs 2021–22 | 20 | 9.700 | 98.286% |
| 2021–22 vs 2022–23 | 100 | 14.810 | 97.383% |
| 2022–23 vs 2023–24 | 100 | 8.620 | 98.477% |
| 2023–24 vs 2024–25 | 100 | 11.270 | 98.009% |
| 2024–25 vs 2025–26 | 100 | 10.610 | 98.125% |

Within-season mean distances range from 3.000 substitutions in 2020–21 (one
pair only) to 9.933 in 2024–25. The most separated season pair in the matrix is
2016–17 versus 2025–26: 37.167 mean substitutions and 93.434% mean identity
across 60 pairs. All 55 season-pair group summaries and the full pairwise data
are in [`results/year_comparison/`](results/year_comparison/); the analysis can
be rerun with [`scripts/10_year_pairwise.py`](scripts/10_year_pairwise.py).
The matrix labels use `seasonal_isolate_` for every row and column: none of
these seasonal groups is a recombinant vaccine product.

These are descriptive sequence distances among a small, selected set, not
population-level estimates, statistical tests, evidence of antigenic change,
or comparisons of vaccine platforms. Sequence pairs are not independent
observations because each sequence appears in many pairs, and the sample sizes
are especially limited for 2016–17 and 2020–21. The values measure substitutions
in the aligned HA sequences, not functional or immune escape effects.

## Pilot vaccine-reference comparison: 2022–23 H1N1pdm09

For the 2022–23 Northern Hemisphere season, WHO recommended an
A/Victoria/2570/2019-like virus for egg-based vaccines and an
A/Wisconsin/588/2019-like virus for cell- or recombinant-based vaccines
([WHO recommendation, 25 February 2022](https://www.who.int/publications/m/item/recommended-composition-of-influenza-virus-vaccines-for-use-in-the-2022-2023-northern-hemisphere-influenza-season)).
Public 566-aa HA translations of those named reference isolates are available
from GenBank: OQ719015.1 and OR533781.1. The source accessions, platform labels,
and provenance are recorded in
[`data/vaccine/2022_23_h1n1_manifest.csv`](data/vaccine/2022_23_h1n1_manifest.csv);
the sequences are in
[`data/vaccine/2022_23_h1n1_references.faa`](data/vaccine/2022_23_h1n1_references.faa).

These are sequences of the named reference isolates, not verified sequences
of the specific WHO candidate vaccine viruses or of manufactured vaccine
antigens. WHO's recommendation is for a virus “like” the named strain, so this
is a first-pass sequence proxy. The specific
[candidate vaccine virus records](https://www.who.int/teams/global-influenza-programme/vaccines/who-recommendations/seasonal-influenza-candidate-vaccine-viruses)
remain to be checked.

The two references were aligned separately against the project's ten selected
2022–23 HA sequences. Those samples span 15 December 2022 to 5 August 2023 and
are geographically uneven (eight Michigan, two China). Compared with the
egg-based reference, the samples have 8–17 amino-acid substitutions (97.00–98.59%
identity); compared with the cell/recombinant-based reference, they have 7–16
substitutions (97.17–98.76% identity). The alignments contain 566 comparable
amino acids and no gaps. All ten samples differ from both references at mature
positions 54, 186, 189, 224, and 259; all ten also differ from the egg-based
reference at position 223.

These are sequence differences in a small selected sample, not an antigenic
match assessment. Per-sample summaries are in
[`results/vaccine_comparison/2022_23/sequence_summary.csv`](results/vaccine_comparison/2022_23/sequence_summary.csv);
per-site comparisons are in the `egg_based` and `cell_recombinant_based`
subdirectories.

## Reference numbering and structural mapping

The default reference,
[`data/ref/ref_A_Missouri_11_2025.faa`](data/ref/ref_A_Missouri_11_2025.faa),
is GenBank accession
[PV502848.1](https://www.ncbi.nlm.nih.gov/nuccore/PV502848.1?report=genbank).
Its feature table annotates the HA coding sequence at nucleotides 21–1721 and
the signal peptide at 21–71. GenBank coordinates are 1-based and inclusive:
the signal peptide is 51 nucleotides, or 17 amino acids. Nucleotides 1–20 are
upstream noncoding sequence. The annotation supports starting
signal-peptide-adjusted numbering at reference amino acid 18.

The record annotates HA1 at nucleotides 72–1052 and HA2 at 1053–1718. Project
mature numbering stays continuous across the HA0 cleavage site; it does not
restart for HA2. These are GenBank annotations, not cleavage measurements by
this workflow. Mapping aligns the reference to modeled PDB residues and
reports actual residue IDs rather than applying a fixed offset. Positions
absent from the structure remain marked as unmodeled. The mapping does not
validate the GenBank feature annotations or infer antigenic sites.

## Structural scaffold limitations

The current scaffold is PDB `7KNA`, not a structure of the Missouri reference.
The [7KNA study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8269962/) reports a
Y98F substitution in its influenza A HA constructs to facilitate production,
with minimal impact on antigenicity. Prior work found that Y98F reduces
receptor-mediated binding and hemagglutination while preserving binding by
tested HA-specific antibodies
([Whittle et al., 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC3993745/)).
In this project's [`results/numbering_map.csv`](results/numbering_map.csv), the
site is Missouri reference 108 (Y), project mature 91, and 7KNA author residue
101 (F). This is an engineered construct difference, not a seasonal mutation;
the paper's Y98F label uses another numbering scheme.

[PDB 9GSP](https://www.rcsb.org/structure/9GSP) is a candidate to evaluate as
an alternative or supplementary H1 scaffold. It is A/Victoria/2570/2019, not
an exact A/Missouri/11/2025 structure; the current comparison reports 96.6%
identity and 488 modeled CA-bearing residues in chain A. Before replacing 7KNA,
verify subtype and chain identity, sequence coverage, residue mapping, and
whether the structure is experimental. Preserve mismatch and unmodeled-position
reporting rather than treating a related PDB sequence as identical to Missouri.

