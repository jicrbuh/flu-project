# Flu HA Drift Project Checklist

Goal: map hemagglutinin (HA) sequence changes across seasons onto a 3D structure, check whether they cluster at antibody epitopes (head) vs conserved regions (stem). Same skills as the pembrolizumab project, antigen side.

Related: [Compugen role](https://cgen.com/careers/career-detail/default.aspx?uid=F3.27F)

## Background
- [x] Read WHO 2026-27 NH recommendation (27 Feb 2026) — **done** — strains: A/Missouri/11/2025 (H1N1)pdm09, A/Darwin/1454/2025 [egg] or A/Darwin/1415/2025 [non-egg] (H3N2), B/Tokyo/EIS13-175/2025 [egg] or B/Pennsylvania/14/2025 [non-egg] (B/Victoria)
- [x] Understand egg vs cell vs recombinant vs mRNA platforms (egg adaptation mutations in HA explain why strains differ by platform)
- [ ] Understand HA basics: head vs stem, receptor-binding site, antigenic sites, why HA drifts
  - [ ] Why it's called hemagglutinin (red cell clumping assay) vs what it does (attachment + membrane fusion)
  - [ ] HA0 → HA1 + HA2 cleavage; low-pH conformational change; fusion peptide
  - [ ] Look at an HA trimer in PyMOL: color head (HA1) vs stem (HA2), find the receptor-binding site
- [x] Understand why NA is secondary (vaccine standardization is HA-based; verify NA content per vaccine)
- [ ] Read about broadly neutralizing antibodies targeting the stem

## Data
- [ ] GISAID EpiFlu: optional. Registration needs identity verification + Database Access Agreement; webmail addresses may be slowed. DAA forbids redistributing GISAID sequences (no raw sequences in a public GitHub repo — scripts + EPI_ISL ID lists + acknowledgment table only). Approval for an individual without an institution: unknown
- [ ] Pull HA sequences for the 2026-27 strains (H1N1 first)
  - [x] got H1N1 PV502848.1 - (A/Missouri/11/2025(H1N1)) segment 4 hemagglutinin -  https://www.ncbi.nlm.nih.gov/nuccore/PV502848.1?report=fasta
- [ ] Pull HA sequences from past seasons from open sources first: NCBI Virus / Influenza Virus Resource (GenBank), BV-BRC. NOTE: Nextstrain seasonal flu builds use GISAID data and are restricted in re-sharing, so they are NOT a fully open source (earlier note here was wrong). Check what the tree page's 'Download Data' offers
- [ ] Check GenBank/BV-BRC coverage of the 2026-27 strains and subclade K (recent strains may be missing)
- [x] Start with H1N1pdm09; use 2022-23 as the one-season pilot

## Vaccine-strain comparison
- [x] Confirm WHO's Northern Hemisphere vaccine-composition archive covers the project seasons and links candidate vaccine virus records: [recommendations](https://www.who.int/teams/global-influenza-programme/vaccines/who-recommendations) and [candidate vaccine viruses](https://www.who.int/teams/global-influenza-programme/vaccines/who-recommendations/seasonal-influenza-candidate-vaccine-viruses)
- [x] Record the 2022-23 Northern Hemisphere WHO recommendations, including the egg- and cell/recombinant-based H1N1-like strains and source links; distinguish WHO recommendations from country-specific vaccine composition
- [x] Retrieve public GenBank HA translations for the named reference isolates A/Victoria/2570/2019 (OQ719015.1) and A/Wisconsin/588/2019 (OR533781.1); the 2026-27 A/Missouri/11/2025 sequence is also available as PV502848.1
- [x] Implement an optional all-vs-all workflow for comparing wild-type HA sequences with vaccine-product sequences within manifest-defined groups, without requiring parent links
- [x] Retrieve the WHO-listed 2022-23 cell-derived CVV HA: A/Wisconsin/588/2019 (MDCK-derived), EPI_ISL_404460, is publicly cross-referenced by GenBank MT058831.1 (protein QIA58836.1; passage C1); its HA translation matches the reference protein WMW30925.1 exactly
- [ ] Retrieve the exact 2022-23 egg-derived seed HA for the A/Victoria/2570/2019-like recommendation; no IVR-215 GenBank record was found, and the WHO egg page does not expose a sequence
- [ ] Obtain the actual 2022-23 recombinant HA construct sequence; WHO recommends that it closely match A/Wisconsin/588/2019 (MDCK-derived), but the report does not provide the manufactured antigen sequence, so OR533781.1 remains a reference proxy
- [ ] Compare each egg seed HA or recombinant antigen sequence with its matched non-egg parental strain; do not treat the distinct A/Victoria and A/Wisconsin references as a controlled platform comparison
- [x] Align both 2022-23 reference sequences with the ten selected seasonal HA sequences; save per-sample and per-site sequence comparisons in `results/vaccine_comparison/2022_23/`
- [ ] Expand the comparison to additional seasons after validating this pilot
- [ ] Search the PDB for an exact strain/construct when useful; record sequence coverage, construct truncations or stabilizing mutations, and whether it is an experimental structure. If none is suitable, map onto a related H1 scaffold and label it as such
- [ ] Retrieve an HA-specific monoclonal antibody example, starting with CR6261 (PDB 3GBN) or FI6v3 (PDB 3ZTN); save antibody chain sequences as FASTA and the antibody–HA complex as mmCIF, with source and chain metadata
- [x] Document that sequence similarity is not proof of antigenic match
- [ ] Add HI/neutralization or other antigenic assay evidence separately if available

## Sequence analysis
- [ ] Install MAFFT and Biopython
- [x] Align HA sequences across seasons
- [x] Compare selected HA sequences within and between seasons; save pairwise
  distances and season-pair summaries under `results/year_comparison/`
- [ ] Identify variable positions; note which changed in which season
- [ ] Separate egg-adaptation changes from genuine antigenic drift where possible

## Current analysis review and next steps (2026-12-09)

### Problems / interpretation limits
- [ ] Answer the headline question: test whether variation differs between HA
  head and stem, and between known antigenic sites and other positions. Current
  passage comparisons and the tree do not answer this.
- [ ] Revisit the meaning of “drift.” Current seasonal counts are distances from
  the 2025 Missouri reference, so older clade-defining substitutions may be
  counted even when fixed within a clade. Report first-seen changes or
  consecutive-season consensus changes, preferably within clade.
- [ ] Improve lineage assignment before clade-specific interpretation. The
  selected metadata currently has 322/323 records with unknown lineage and one
  explicit `swl` label. Check Nextclade's available H1N1pdm HA datasets
  (`nextclade dataset list`), verify the `swl` record as a possible swine-variant
  human infection, and identify non-pdm09 sequences before analysis.
- [ ] Use the full eligible set where appropriate. Position-level counting for
  19,808 sequences of 566 aa should be feasible; reserve capped stratified
  sampling for analyses that need balanced samples, such as the current tree,
  and document the reason for each sampling choice.
- [ ] Treat egg comparisons as exploratory. Reproduce the reported Fisher exact
  tests for E235D (5/8 egg vs 1/10 original; reported p≈0.043) and Q223R
  (3/6 egg vs 0/10; reported p≈0.036), and correct for testing across positions
  and seasons. Verify and cite the published report of Q223R as an egg-adaptation
  positive control. Treat E235D as a lead until independently supported.
- [ ] Account for recent-season incompleteness: GenBank submission lag may make
  2025–26 counts thin; report retrieval date and denominators.
- [ ] Check PDB 9GSP on RCSB (title, experimental method, construct, and chain
  sequence) before deciding whether to add or switch from 7KNA. Keep mismatch
  and unmodeled-position reporting for any structure.

### Next steps, in order
1. [ ] Run Nextclade on HA sequences, first checking available datasets; add
   per-sequence clade and substitution annotations, then flag/exclude
   non-pdm09 records according to documented criteria.
2. [ ] Rebuild seasonal drift outputs as first-seen and consecutive-season
   changes, stratified by clade where possible; distinguish these from distance
   to the 2025 reference.
3. [ ] Test head-versus-stem and antigenic-site variation: normalize by region
   length, compare with a permutation null, add relative surface exposure, and
   include a cited published antigenic-site map.
4. [ ] Extend egg/cell passage comparisons within clade, use the full eligible
   comparison set where appropriate, and correct for multiple testing. Use
   Q223R as a positive-control candidate only after verifying its source.
5. [ ] Evaluate 9GSP as an alternative or supplementary structure and retain
   coverage, mismatch, and unmodeled-residue checks.
6. [ ] Record the exact Entrez query, retrieval date, and complete eligible
   accession list; add a submitting-laboratory acknowledgment table.
7. [ ] Repository/release hygiene: investigate GitHub's reported 97% HTML
   language mix and check for committed rendered output; keep generated site
   output ignored unless intentionally publishing it. Add a LICENSE, repository
   description and topics, virtual-environment setup instructions, and a
   version tag for each published analysis.

## Structure mapping
- [ ] Pick an HA structure from the PDB for the chosen subtype
- [ ] Check numbering (H3 numbering convention vs PDB resi; verify with a landmark residue, same lesson as Chothia/PyMOL mismatch)
- [ ] Color variable positions on the structure in PyMOL
- [ ] Mark known antigenic sites / receptor-binding site (look up published epitope maps)
- [ ] Check: do drifting positions cluster on the head near epitopes? Is the stem conserved?
- [ ] Overlay an antibody-bound HA structure (head-binding vs stem-binding) and see which variable positions fall in the footprint
- [ ] Map the experimentally observed antibody-contact footprint onto the current H1 reference; account for HA subtype, sequence differences, and any truncated HA construct (3GBN is an older H1 stem fragment)

## Writeup
- [ ] Put pipeline in a GitHub repo (alignment script, mapping script, PyMOL session)
- [ ] Short README: question, data sources, method, figure, findings, caveats
- [ ] Note limitations (sampling bias in sequence databases, egg vs non-egg, one subtype only)

## Stretch
- [ ] Repeat for second subtype or B/Victoria
- [ ] Link to antibody engineering: which epitope would a therapeutic or broadly neutralizing antibody need to avoid drifting positions?
- [ ] Compare mutation density head vs stem quantitatively

## Concepts covered so far (discussion; verify details against sources)
- [x] Strain selection process (GISRS surveillance, sequencing, ferret HI, human serology, manufacturing lead time)
- [x] Platform lists: egg vs cell/recombinant/nucleic acid; why picks differ (egg adaptation)
- [x] Notation: A(H1N1)pdm09, strain naming A/Place/#/Year, B/Victoria lineage, "-like"
- [x] Trivalent vs quadrivalent (Yamagata dropped; verify)
- [x] Zoonotic H5; receptor specificity (α2,3 vs α2,6); why few human-to-human cases
- [x] Clade nomenclature: H1 6B.1A.5a.2a.1 / D.3.1; H3 2a.3a.1 / J / K (= J.2.4.1)
- [x] Why vaccines aren't 100% effective; mucosal (FluMist) vs injected; pre-existing and anti-vector immunity
- [x] Antiviral resistance surveillance (H275Y, I223V + S247N in NA; baloxavir/PA)
- [x] Passage level and SIAT/MDCK cell culture; reading an HI table

## Findings to verify / follow up
- [ ] Authoritative subclade of A/Missouri/11/2025 (one source says D.3.1, another D.3.1.1) — check WHO report or Nextstrain
- [ ] Authoritative defining HA substitutions for H3N2 subclade K (T135K, S144N vs K2N, Q173R — sources disagree)
- [ ] Does S144N create an N-glycosylation motif (depends on residue 146)? Links to liability scan idea
- [ ] H1pdm09 numbering (signal peptide removed) vs PDB residue numbers; H3 numbering convention
- [ ] Check GISAID metadata for passage history; prefer original-specimen sequences to avoid culture artifacts

## Reading to add
- [ ] Canadian SPSN paper (Eurosurveillance 2024, 5a.2a/5a.2a.1 HA substitutions modeled on PDB 7KNV in PyMOL) — closest published analogue to this project
- [ ] England early characterisation + VE paper on subclade K (autumn 2025)

## Project ideas branching from discussion
- [ ] H3N2 subclade K: map T135K / S144N (H3 numbering) on an H3 HA structure; check antigenic sites
- [ ] N1 neuraminidase: map H275Y, I223V, S247N relative to bound oseltamivir (find PDB entry)
- [ ] H5 stretch: compare avian H5 HA vs seasonal H1 head and stem; receptor-binding positions
