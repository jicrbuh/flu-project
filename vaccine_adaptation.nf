nextflow.enable.dsl = 2

params {
  sequences = null
  manifest = null
  outdir = 'results/vaccine_adaptation'
  signal_peptide_length = 17
}

workflow {
  if (!params.sequences || !params.manifest) {
    error('Provide --sequences and --manifest for grouped wild-type/vaccine HA sequences.')
  }

  compare_vaccine_sets(
    file(params.sequences, checkIfExists: true),
    file(params.manifest, checkIfExists: true),
    params.signal_peptide_length
  )
}

process compare_vaccine_sets {
  tag { manifest.getName() }
  publishDir params.outdir, mode: 'copy'

  input:
  path sequences
  path manifest
  val signal_peptide_length

  output:
  path 'aligned_sequences.faa'
  path 'pairwise_summary.csv'
  path 'site_differences.csv'

  script:
  """
  mafft --auto "${sequences}" > aligned_sequences.faa
  python3 "${projectDir}/scripts/09_vaccine_adaptation.py" \\
    --alignment aligned_sequences.faa \\
    --manifest "${manifest}" \\
    --signal-peptide-length ${signal_peptide_length} \\
    --summary-output pairwise_summary.csv \\
    --differences-output site_differences.csv
  """
}
