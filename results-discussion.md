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

