nextflow.enable.dsl = 2

def loadEntrezEmail() {
  def envFile = new File("${projectDir}/.env")
  if (envFile.exists()) {
    def match = envFile.readLines().find { it.startsWith('ENTREZ_EMAIL=') }
    if (match) {
      return match.split('=', 2)[1].trim()
    }
  }
  return System.getenv('ENTREZ_EMAIL') ?: 'you@example.com'
}

params {
  email = loadEntrezEmail()
  subtype = 'H1N1'
  seasons = [
    '2016_17', '2017_18', '2018_19', '2019_20', '2020_21',
    '2021_22', '2022_23', '2023_24', '2024_25', '2025_26'
  ]
  n_per_stratum = 10
  seed = 42
  retmax = 0
  run_structure = true
  min_length = 566
  signal_peptide_length = 17
  // For future seasons, store the season -> HA structure mapping in a config file or command-line override.
  season_structure_map = [
    '2025_26': '7KNA'
  ]
  pdb_id = '7KNA'
  chain = 'A'
  reference = 'data/ref/ref_A_Missouri_11_2025.faa'
}

workflow {
  def run_structure = params.run_structure.toString().toBoolean()
  if (params.subtype != 'H1N1' && params.reference == 'data/ref/ref_A_Missouri_11_2025.faa') {
    error "A subtype-matched --reference is required when subtype is ${params.subtype}"
  }
  if (params.subtype != 'H1N1' && run_structure && params.pdb_id == '7KNA') {
    error "A subtype-matched --pdb_id is required for structural analysis of ${params.subtype}; use --run_structure false to skip it"
  }

  fetch_ch = Channel.fromList(params.seasons.collect { season -> tuple(season, params.subtype) })
  fetched = fetch(fetch_ch)

  selected = select(fetched.collect())
  selected_fasta = selected.map { it[0] }
  selected_meta = selected.map { it[1] }

  ref_path = file("${projectDir}/${params.reference}")
  aln = align(selected_fasta, Channel.fromPath(ref_path))
  variability_out = variability(aln, selected_meta)
  phylogeny_out = phylogeny(aln, selected_meta)
  if (run_structure) {
    structure_file = fetch_structure()
    numbering_out = numbering(Channel.fromPath(ref_path), structure_file)
    structure_report_out = structure_report(variability_out.map { it[2] }, numbering_out.map { it[0] })
    pymol_out = pymol(structure_report_out.map { it[0] })
    validate(
      variability_out.map { it[0] },
      variability_out.map { it[1] },
      variability_out.map { it[2] },
      variability_out.map { it[3] },
      variability_out.map { it[4] },
      phylogeny_out.map { it[0] },
      phylogeny_out.map { it[1] },
      numbering_out.map { it[0] },
      numbering_out.map { it[1] },
      structure_report_out.map { it[0] },
      structure_report_out.map { it[1] },
      pymol_out
    )
  } else {
    validate_core(
      variability_out.map { it[0] },
      variability_out.map { it[1] },
      variability_out.map { it[2] },
      variability_out.map { it[3] },
      variability_out.map { it[4] },
      phylogeny_out.map { it[0] },
      phylogeny_out.map { it[1] }
    )
  }
}

process fetch {
  tag { season }
  maxForks 1
  publishDir 'data/raw', mode: 'copy'

  input:
  tuple val(season), val(subtype)

  output:
  tuple path("${season}_${subtype.toLowerCase().replaceAll(/[^a-z0-9]+/, '_')}.faa"),
        path("${season}_${subtype.toLowerCase().replaceAll(/[^a-z0-9]+/, '_')}_meta.csv")

  script:
  def retmax_arg = params.retmax > 0 ? "--retmax ${params.retmax}" : ""
  """
  python3 ${projectDir}/scripts/01_fetch.py \
    --season ${season} \
    --subtype "${subtype}" \
    --email "${params.email}" \
    --output-dir . \
    ${retmax_arg}
  """
}

process select {
  publishDir 'data/selected', mode: 'copy'

  input:
  path raw_files

  output:
  tuple path('selected_*.faa'), path('selected_meta.csv'),
        path('eligible_sequences.faa'), path('eligible_meta.csv')

  script:
  """
  python3 ${projectDir}/scripts/02_select.py \
    --n-per-stratum ${params.n_per_stratum} \
    --seed ${params.seed} \
    --min-length ${params.min_length} \
    --input-dir . \
    --output-dir .
  """
}

process align {
  publishDir 'results', mode: 'copy'

  input:
  path selected_fa
  path reference_fa

  output:
  path 'aln.faa'

  script:
  """
  cat ${reference_fa} ${selected_fa} > all.faa
  mafft --auto all.faa > aln.faa
  """
}

process variability {
  publishDir 'results', mode: 'copy'

  input:
  path aln_fa
  path meta_csv

  output:
  tuple path('variability.csv'), path('drift.csv'), path('drift_detail.csv'),
        path('variation_by_subtype_season.csv'), path('passage_association.csv')

  script:
  """
  python3 ${projectDir}/scripts/04_variability.py \
    --alignment ${aln_fa} \
    --meta ${meta_csv} \
    --signal-peptide-length ${params.signal_peptide_length} \
    --output-dir .
  """
}

process phylogeny {
  publishDir 'results', mode: 'copy'

  input:
  path aln_fa
  path meta_csv

  output:
  tuple path('phylogeny.nwk'), path('phylogeny_metadata.csv')

  script:
  """
  python3 ${projectDir}/scripts/11_phylogeny.py \
    --alignment ${aln_fa} \
    --meta ${meta_csv} \
    --output-dir .
  """
}

process fetch_structure {
  tag { "${params.pdb_id}:${params.chain}" }
  publishDir 'data/structure', mode: 'copy'

  output:
  path 'structure.cif'

  script:
  """
  curl --fail --location --silent --show-error \
    "https://files.rcsb.org/download/${params.pdb_id}.cif" \
    --output structure.cif
  """
}

process structure_report {
  publishDir 'results', mode: 'copy'

  input:
  path drift_detail_csv
  path numbering_map_csv

  output:
  tuple path('structural_drift.csv'), path('structure_validation.txt')

  script:
  """
  python3 ${projectDir}/scripts/06_structure_report.py \
    --drift-detail ${drift_detail_csv} \
    --numbering-map ${numbering_map_csv} \
    --pdb-id "${params.pdb_id}" \
    --chain "${params.chain}" \
    --output-dir .
  """
}

process pymol {
  publishDir 'results', mode: 'copy'

  input:
  path structural_drift_csv

  output:
  path 'drift.pml'

  script:
  """
  python3 ${projectDir}/scripts/05_pymol.py \
    --drift-csv ${structural_drift_csv} \
    --pdb-id "${params.pdb_id}" \
    --chain "${params.chain}" \
    --output-dir .
  """
}

process validate {
  publishDir 'results', mode: 'copy'

  input:
  path variability_csv
  path drift_csv
  path drift_detail_csv
  path variation_by_subtype_season_csv
  path passage_association_csv
  path phylogeny_nwk
  path phylogeny_metadata_csv
  path numbering_map_csv
  path numbering_check_txt
  path structural_drift_csv
  path structure_validation_txt
  path pymol_file

  output:
  path 'validation_summary.txt'

  script:
  """
  python3 - <<'PY'
from pathlib import Path
import csv

required = [
    Path("${variability_csv}"),
    Path("${drift_csv}"),
    Path("${drift_detail_csv}"),
    Path("${variation_by_subtype_season_csv}"),
    Path("${passage_association_csv}"),
    Path("${phylogeny_nwk}"),
    Path("${phylogeny_metadata_csv}"),
    Path("${numbering_map_csv}"),
    Path("${numbering_check_txt}"),
    Path("${structural_drift_csv}"),
    Path("${structure_validation_txt}"),
    Path("${pymol_file}"),
]

missing_or_empty = []
for path in required:
    if not path.exists():
        missing_or_empty.append(f"missing: {path}")
    elif path.stat().st_size == 0:
        missing_or_empty.append(f"empty: {path}")

if missing_or_empty:
    for msg in missing_or_empty:
        print(msg)
    raise SystemExit(1)

for csv_path in [
    Path("${variability_csv}"),
    Path("${drift_csv}"),
    Path("${drift_detail_csv}"),
    Path("${variation_by_subtype_season_csv}"),
    Path("${structural_drift_csv}"),
]:
    with csv_path.open() as fh:
        rows = list(csv.reader(fh))
    if len(rows) <= 1:
        raise SystemExit(f"{csv_path.name} has no data rows")

numbering_map = Path("${numbering_map_csv}")
with numbering_map.open() as fh:
    reader = csv.DictReader(fh)
    if reader.fieldnames is None:
        raise SystemExit("numbering_map.csv is missing a header")
    required_cols = {
        "ref_index", "mature_index", "pdb_chain", "pdb_resi",
        "pdb_aa", "identity_match", "mapping_status",
    }
    missing_cols = required_cols - set(reader.fieldnames)
    if missing_cols:
        raise SystemExit(f"numbering_map.csv missing required columns: {sorted(missing_cols)}")
    map_rows = list(reader)
if not map_rows:
    raise SystemExit("numbering_map.csv has no data rows")
for row in map_rows:
    if row["mapping_status"] == "modeled" and not row["pdb_resi"]:
        raise SystemExit("numbering_map.csv marks a residue modeled without a PDB residue ID")

check_path = Path("${numbering_check_txt}")
with check_path.open() as fh:
    check_text = fh.read().strip()
if not check_text.startswith("STRUCTURE CHAIN MAPPING PASSED"):
    raise SystemExit("numbering_check.txt does not report a passing chain mapping")

structure_check = Path("${structure_validation_txt}").read_text().strip()
if not structure_check.startswith("STRUCTURAL DRIFT REPORT GENERATED"):
    raise SystemExit("structure_validation.txt is missing its report status")

summary = "validation_summary.txt"
with Path(summary).open("w") as out:
    out.write("VALIDATION PASSED" + chr(10))
    out.write("variability_csv=" + Path("${variability_csv}").name + chr(10))
    out.write("drift_csv=" + Path("${drift_csv}").name + chr(10))
    out.write("drift_detail_csv=" + Path("${drift_detail_csv}").name + chr(10))
    out.write("variation_by_subtype_season_csv=" + Path("${variation_by_subtype_season_csv}").name + chr(10))
    out.write("passage_association_csv=" + Path("${passage_association_csv}").name + chr(10))
    out.write("phylogeny_nwk=" + Path("${phylogeny_nwk}").name + chr(10))
    out.write("numbering_map_csv=" + Path("${numbering_map_csv}").name + chr(10))
    out.write("structural_drift_csv=" + Path("${structural_drift_csv}").name + chr(10))
    out.write("structure_validation_txt=" + Path("${structure_validation_txt}").name + chr(10))
    out.write("pymol_file=" + Path("${pymol_file}").name + chr(10))

print("VALIDATION PASSED")
PY
  """
}

process validate_core {
  publishDir 'results', mode: 'copy'

  input:
  path variability_csv
  path drift_csv
  path drift_detail_csv
  path variation_by_subtype_season_csv
  path passage_association_csv
  path phylogeny_nwk
  path phylogeny_metadata_csv

  output:
  path 'validation_summary.txt'

  script:
  """
  python3 - <<'PY'
from pathlib import Path
import csv

required = [
    Path("${variability_csv}"),
    Path("${drift_csv}"),
    Path("${drift_detail_csv}"),
    Path("${variation_by_subtype_season_csv}"),
    Path("${passage_association_csv}"),
    Path("${phylogeny_nwk}"),
    Path("${phylogeny_metadata_csv}"),
]

for path in required:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit(f"missing or empty output: {path}")

for path in [
    Path("${variability_csv}"),
    Path("${drift_csv}"),
    Path("${drift_detail_csv}"),
    Path("${variation_by_subtype_season_csv}"),
]:
    with path.open(newline="") as handle:
        if sum(1 for _ in csv.reader(handle)) <= 1:
            raise SystemExit(f"{path.name} has no data rows")

with Path("validation_summary.txt").open("w") as output:
    output.write("VALIDATION PASSED" + chr(10))
    for path in required:
        output.write(path.name + chr(10))

print("VALIDATION PASSED")
PY
  """
}

process numbering {
  publishDir 'results', mode: 'copy'

  input:
  path ref_fa
  path structure_file

  output:
  tuple path('numbering_map.csv'), path('numbering_check.txt')

  script:
  """
  python3 ${projectDir}/scripts/03_numbering.py \
    --reference ${ref_fa} \
    --structure ${structure_file} \
    --pdb-id "${params.pdb_id}" \
    --chain "${params.chain}" \
    --signal-peptide-length ${params.signal_peptide_length} \
    --output-dir .
  """
}
