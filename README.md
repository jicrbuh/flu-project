# Flu HA Drift Project

This repository contains a small workflow for exploring seasonal influenza HA sequence drift, aligning sequences to a reference, and generating summary outputs for downstream analysis and visualization.

The project combines:

- a Python-based fetch/filter pipeline for seasonal influenza HA records
- a Nextflow workflow orchestrating the steps
- Quarto-based project pages for overview and results
- output tables and a PyMOL script for structural visualization

## Repository layout

- `main.nf` — main Nextflow workflow
- `scripts/` — Python processing scripts
  - `01_fetch.py` — fetch seasonal GenBank records
  - `02_select.py` — select and filter candidate sequences
  - `03_numbering.py` — align the reference to modeled PDB-chain residues and map coordinates
  - `04_variability.py` — compute variability, drift, and per-season substitutions
  - `05_pymol.py` — generate a PyMOL script from structure-aware drift positions
  - `06_structure_report.py` — combine drift counts with the validated structure mapping
- `data/` — input/reference and fetched records
- `results/` — workflow outputs such as alignment, drift tables, and validation files
- `entries/` and `project-overview.qmd` — Quarto content for the website
- `_quarto.yml` — Quarto site configuration

## Requirements

- Python 3
- Nextflow
- Quarto (for the website)
- MAFFT (for sequence alignment)
- Biopython, pandas, and other Python dependencies in `requirements.txt`
- Optional: PyMOL for viewing generated `.pml` output

On macOS, install MAFFT with Homebrew:

```bash
brew install mafft
```

Install Python dependencies:

```bash
python3 -m pip install -r requirements.txt
```

## Configuration

Create a local environment file from the example if needed:

```bash
cp .env.example .env
```

Set your email for NCBI Entrez access in `.env`:

```bash
ENTREZ_EMAIL=you@example.com
```

If you have an NCBI API key, you can also export it for the fetch step:

```bash
export NCBI_API_KEY="your_api_key_here"
```

## Run the workflow

From the project root:

```bash
nextflow run main.nf
```

This runs the seasonal fetch/select/alignment/variability/coordinate-mapping/structure-report/PyMOL pipeline and publishes outputs into the project folders.

## Outputs

Typical outputs include:

- `data/raw/<season>.faa`
- `data/raw/<season>_meta.csv`
- `data/selected/selected_*.faa`
- `results/aln.faa`
- `results/variability.csv`
- `results/drift.csv`
- `results/drift_detail.csv` — substitution counts, sample denominators, and drift fractions by residue and season
- `results/numbering_map.csv` — reference positions mapped to actual modeled PDB residue IDs, including unmodeled positions
- `results/numbering_check.txt` — chain-alignment coverage and identity checks
- `results/structural_drift.csv` — detailed drift table joined to PDB coordinates, with absent residues marked
- `results/structure_validation.txt` — mapping/report summary and unmapped drift positions
- `results/drift.pml`
- `results/validation_summary.txt`

## Render structure figures locally

After running the workflow, create a PyMOL script for the current mapped drift data and open it:

```bash
python3 scripts/07_make_pymol_figures.py --season 2024_25
pymol figures/2024_25_structure_views.pml
```

The script writes four PNG views under `figures/`. They show chains A/B/C in red/green/blue, mapped non-zero drift positions for the requested season as yellow spheres on the selected chain, and mature HA residue numbers as labels. These figures are rendered from the current `results/structural_drift.csv`, so they may differ from the older images on the published site.

To generate views showing only chain A (one HA protomer), use the protomer generator:

```bash
python3 scripts/08_make_pymol_protomer_figures.py
pymol figures/all_seasons_first_appearance_protomer_A_views.pml
```

By default, the four protomer views color mapped drift sites by the first season they were observed as variable, leaving the trimer images unchanged. Each site is shown once; if it is variable in multiple seasons, its color indicates its earliest such season in the dataset. The color key is 2021_22 blue, 2022_23 vermilion, 2023_24 green, 2024_25 purple, and 2025_26 orange. These are seasonal sequence differences mapped to the structure, not necessarily newly arisen mutations in that season. The default angles are the initial orientation, an X-axis rotation of 30°, a Y-axis rotation of 180°, and an X-axis rotation of 285°.

To preview alternative orientations without overwriting those four views, pass absolute rotation angles. For example, this produces eight candidate images:

```bash
python3 scripts/08_make_pymol_protomer_figures.py \
  --angles 60 75 105 120 240 255 285 300
pymol figures/all_seasons_first_appearance_protomer_A_angle_options.pml
```

Candidate filenames include their rotation, such as `all_seasons_first_appearance_protomer_A_candidate_60deg.png`.
The default rotation axis is `y`; use `--axis x` to tilt the protomer or `--axis z` to roll it. For example, these X-axis previews were rendered without changing the existing Y-axis candidates:

```bash
python3 scripts/08_make_pymol_protomer_figures.py \
  --axis x \
  --angles 30 45 60 75 285 300 315 330
pymol figures/all_seasons_first_appearance_protomer_A_angle_options_x.pml
```

To inspect or adjust the generated PyMOL commands before rendering, open `figures/2024_25_structure_views.pml` in a text editor. If labels still overlap, generate smaller labels:

```bash
python3 scripts/07_make_pymol_figures.py --season 2024_25 --label-size 8
```

Run the generated `.pml` with PyMOL again to regenerate the PNGs.

## Quarto site

To preview the website locally:

```bash
quarto preview
```

To render the site:

```bash
quarto render
```

## Notes

This project is meant for reproducible analysis and exploratory structural interpretation. The drift outputs are generated from sequence data, but structural interpretation should be treated with caution and validated against the actual model and residue mapping before drawing strong biological conclusions.

The structure mapping aligns the reference sequence to modeled residues (residues with CA atoms) in the configured PDB chain. It reports actual PDB residue IDs rather than assuming a constant numbering offset. Drift positions absent from the model remain in `structural_drift.csv` and are excluded from the PyMOL selections.

### Missouri reference signal-peptide annotation

The default reference, [`ref_A_Missouri_11_2025.faa`](data/ref/ref_A_Missouri_11_2025.faa), is GenBank accession [PV502848.1](https://www.ncbi.nlm.nih.gov/nuccore/PV502848.1?report=genbank). Its GenBank feature table annotates the HA coding sequence at nucleotides 21–1721 and the signal peptide at nucleotides 21–71. GenBank coordinates are 1-based and inclusive, so this is 71 - 21 + 1 = 51 nucleotides, or 17 amino acids. The coding sequence starts at nucleotide 21; nucleotides 1–20 are upstream noncoding sequence, not part of the protein. The annotation therefore supports starting signal-peptide-adjusted numbering at reference amino acid 18.

The same record annotates HA1 at nucleotides 72–1052 and HA2 at 1053–1718. The project's signal-peptide-adjusted numbering remains continuous across HA1 and HA2; it does not restart at the HA0 cleavage site. This is a GenBank annotation for the Missouri sequence, not a cleavage experiment performed by this workflow. The structure-mapping validation checks sequence alignment and coordinates; it does not independently validate GenBank feature annotations, assign antigenic sites, or prove an antigenic effect.

### Known engineered difference in 7KNA

The [7KNA study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8269962/) reports a Y98F substitution in its influenza A HA constructs to facilitate production, with minimal impact on antigenicity. Prior work found that Y98F reduces HA's receptor-mediated binding to cells and hemagglutination while preserving binding by tested HA-specific antibodies ([Whittle et al., 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC3993745/)). In this project's [numbering map](results/numbering_map.csv), the site is Missouri reference 108 (Y), project mature 91, and 7KNA author residue 101 (F). This is an engineered structure-construct difference, not a seasonal mutation; the paper's Y98F label uses a different numbering scheme.

### HA head, stalk, and conservation

Published sequence analyses and reviews describe the HA globular head as relatively variable and responsible for much antigenic drift, while the stalk is comparatively conserved and contains the fusion machinery. For example, [Mallajosyula et al. (2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4481277/) analyzed H3 HA sequences and reported greater conservation in the stem than the head; [Nachbagauer and Krammer (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5389886/) review the head's antigenic variability and the stalk's role in fusion. A plausible explanation is that antibody pressure favors changes in the exposed head, while changes to fusion-related stalk structure can impair function. This is a general tendency, not a rule: the head also contains constrained functional sites, and the stalk can vary.

A descriptive check of this project's data is consistent with that tendency. Across the 483 7KNA chain-A positions modeled in the structure, 129 are in PDB-annotated alpha helices and 354 are elsewhere. The table shows the share of positions with a non-reference amino acid in at least one of the ten selected sequences for that season:

| Season | Alpha-helical positions | Other modeled positions |
| --- | ---: | ---: |
| 2021_22 | 6/129 (4.7%) | 23/354 (6.5%) |
| 2022_23 | 5/129 (3.9%) | 21/354 (5.9%) |
| 2023_24 | 6/129 (4.7%) | 16/354 (4.5%) |
| 2024_25 | 4/129 (3.1%) | 19/354 (5.4%) |
| 2025_26 | 1/129 (0.8%) | 16/354 (4.5%) |

This is a small, selected sample and a descriptive comparison, not a statistical test or evidence that a particular helix is functionally constrained. The site colors in the all-season protomer figure mark the first season a site differs from the Missouri reference in the selected data; they do not measure conservation, mutation timing, or fitness effect. The underlying values are in [`variability.csv`](results/variability.csv), and the structure coordinates and helix annotations are in [`structure.cif`](data/structure/structure.cif).

### Next structural step: consider another PDB candidate

The current `7KNA` scaffold should be replaced or supplemented if a more appropriate H1 structure is available. [PDB 9GSP](https://www.rcsb.org/structure/9GSP) is a stronger current candidate than 7KNA: it is a full-length H1 hemagglutinin with 96.6% identity to the Missouri reference and 488 modeled CA-bearing residues in chain A.

9GSP is A/Victoria/2570/2019, not an exact A/Missouri/11/2025 structure. It has 566 residues and differs from Missouri at 19 positions, so the replacement should preserve `pdb_aa`, `identity_match`, and unmodeled-position reporting rather than treating the PDB sequence as the Missouri sequence.

Before changing `pdb_id` in `main.nf`, verify:

- the candidate matches H1N1 and the intended HA chain,
- sequence identity and coverage are at least as good as or better than 7KNA,
- the modeled chain and residue numbering are complete enough for the drift positions,
- the structure is experimental and not merely a computed model, unless a validated homology model is the explicit goal,
- 9GSP or another candidate improves on 7KNA rather than introducing worse gaps or mismatches.

If no exact Missouri structure is found, document that the selected PDB is a related H1 structural scaffold and keep all biological claims exploratory.
