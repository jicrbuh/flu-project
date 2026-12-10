# Flu HA Drift Project

This project uses a reproducible Nextflow workflow to compare seasonal influenza
HA sequences, quantify differences from a reference, and map those differences
to a structural model. For findings and interpretation caveats, see
[Results and discussion](results-discussion.md).

## Requirements

Python 3, Nextflow, and MAFFT are required to run the analysis. Quarto is needed
for the website, and PyMOL is optional for rendering structure figures.

Install Python dependencies and, on macOS, MAFFT:

```bash
python3 -m pip install -r requirements.txt
brew install mafft
```

## Configuration

Set an email address for NCBI Entrez access in a local `.env` file:

```bash
cp .env.example .env
```

Add your email to `.env`:

```dotenv
ENTREZ_EMAIL=you@example.com
```

## Run

```bash
nextflow run main.nf
```

The workflow fetches and filters sequences, aligns them, computes per-season
variability, maps positions to the configured structure, and writes reports.
Key outputs include:

- `results/variability.csv` — per-position, per-season differences
- `results/drift_detail.csv` — per-residue, per-season substitutions, counts, and fractions
- `results/numbering_map.csv` — reference positions mapped to PDB residue IDs
- `results/structural_drift.csv` — drift data joined to structure coordinates
- `results/structure_validation.txt` — mapping coverage and validation summary

## Compare seasonal HA sequences

After running the seasonal workflow, compare every selected HA sequence pair
within and between seasons:

```bash
python3 scripts/10_year_pairwise.py
```

The script uses `results/aln.faa` and `data/selected/selected_meta.csv`. It
filters the alignment to the metadata-listed seasonal sequences, excluding any
reference-only records. Outputs are written to `results/year_comparison/`:

- `sequence_pairwise_distances.csv` — one row per sequence pair
- `season_pair_summary.csv` — distance distributions for every within-season
  and between-season group
- `mean_substitution_matrix.csv` and `mean_identity_matrix.csv` — season-by-
  season averages; row and column labels begin with `seasonal_isolate_` to
  distinguish these isolates from vaccine-product sequences. Diagonal cells
  show within-season diversity.

Only unambiguous amino acids in the shared alignment region contribute to
identity and substitution counts. Terminal coverage and internal indels are
reported separately. These descriptive comparisons are not independent
statistical samples: sequences are reused across pairs, and the selected
sequence counts vary by season.

## Generate structure figures

```bash
python3 scripts/08_make_pymol_protomer_figures.py
pymol figures/all_seasons_first_appearance_protomer_A_views.pml
```

The generator writes four PNG views under `figures/`; run it with `--help` for
options such as alternate angles.

## Website

Preview the Quarto site locally:

```bash
quarto preview
```

Publish the site to GitHub Pages from the repository root:

```bash
quarto publish gh-pages
```

The Quarto site is configured in [`_quarto.yml`](_quarto.yml); its results page
is [`index.qmd`](index.qmd). GitHub Pages must be configured to deploy from the
`gh-pages` branch (root). The rendered `_site/` directory is generated locally
and is not committed.

## Compare wild-type and vaccine HA sequence sets

The optional `vaccine_adaptation.nf` workflow compares every wild-type HA with
every vaccine-product HA in the same `comparison_group` and subtype. The
unaligned amino-acid FASTA may contain multiple sequences; each FASTA ID must
have one row in the
[manifest template](data/vaccine/vaccine_adaptation_manifest.template.csv).
Use `wild_type` or `vaccine_product` for `sequence_role`, and provide sequence
provenance. Season, subtype, platform, source, and accession are recorded for
each sequence. No parent relationship is assumed.

```bash
nextflow run vaccine_adaptation.nf \
  --sequences data/vaccine/ha_sets.faa \
  --manifest data/vaccine/ha_sets.csv \
  --outdir results/vaccine_adaptation/2022_23

```

Each group/subtype produces the full wild-type × vaccine-product comparison
set. `pairwise_summary.csv` contains one row per comparison, and
`site_differences.csv` lists substitutions and internal indels. Terminal
sequence coverage differences are reported separately, not counted as
mutations. The wild-type sequence anchors mature numbering using the configured
17-residue signal-peptide offset. Recommendation-reference sequences are
proxies, not verified product sequences, unless their product identity is
confirmed.
