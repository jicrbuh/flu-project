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

## Generate structure figures

```bash
python3 scripts/08_make_pymol_protomer_figures.py
pymol figures/all_seasons_first_appearance_protomer_A_views.pml
```

The generator writes four PNG views under `figures/`; run it with `--help` for
options such as alternate angles.

## Website

```bash
quarto preview
```

The Quarto site is configured in [`_quarto.yml`](_quarto.yml); its results page
is [`index.qmd`](index.qmd).
