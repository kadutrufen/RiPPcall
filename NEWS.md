# RiPPcall 0.99.2

- Fixed `inst/nextflow/main.nf` (`HMMSCAN_DOMAINS` -> `HMMSEARCH_DOMAINS`) to
  run `hmmsearch --domtblout` (matching `parse_hmmer_domtblout()` column
  order) and stage only the single `.hmm` file supplied to `--hmm_db`.
- Added a defensive `hmmscan --domtblout` header check inside
  `parse_hmmer_domtblout()` (`R/input_parsers.R`) with unit tests in
  `tests/testthat/test-rbs-and-parsers.R`.
- Hardened `-profile metacentrum` in `inst/nextflow/nextflow.config` by removing
  `process.queue = "default"` for native PBS routing, tuning `executor`
  polling/timeout settings, disabling default container engines, isolating the
  runtime R/OMP environment in `beforeScript`, adding optional
  `--conda_env_bin` `PATH` injection, and using closure-based `clusterOptions`.
- Verified cross-platform SHA-256 parity across five Antarctic assemblies
  between local Linux and MetaCentrum PBS Pro and updated documentation for
  `hmmsearch` and `--conda_env_bin` usage.

# RiPPcall 0.99.1

- Fixed multi-contig domain feature key matching in `R/precursor_calling.R` so
  real multi-contig assemblies and MAGs (`genome_id != seqnames`) consistently
  use `candidate_uuid` (`genome_id::protein_id`) and `nearest_anchor_uuid`
  (`genome_id::nearest_anchor_id`) across non-precursor domain vetoing,
  truncated-maturase coverage gating (`< 0.35`), paralog rescue passes,
  targeted rescues (`wgk`, `sagd`, `mbnc`, compact cysteine-rich), and
  exploratory/provenance annotation.
- Added synthetic multi-contig unit test suite
  (`tests/testthat/test-multicontig-physics.R`) asserting all six multi-contig
  domain rules when `genome_id != seqnames`.
- Updated benchmark verification (`inst/scripts/verify_frozen_v11_parity.R`)
  with `--full_mibig` full 1,814-locus MIBiG parity and updated clean
  multi-contig 50-Polar assertions.
- Updated `inst/nextflow/main.nf` (`AGGREGATE_RIPPCALL_TABLES` uniform column
  reading across sparse chunks, `genome_id` extraction, and process `stub:`
  blocks), `.github/workflows/R-CMD-check.yaml` (`RELEASE_3_24`), and
  reverted `Depends: R (>= 4.4.0)` for HPC compatibility.

# RiPPcall 0.99.0

- Initial Bioconductor-ready release packaging the validated bacterial RiPP
  precursor identification and four-pillar multi-precursor coordination
  engines.
- Added the `RiPPLocus` S4 container with `all_candidates()`,
  `high_confidence_precursors()`, `core_precursors()`,
  `short_orf_motif_calls()`, `exploratory_hypotheses()`,
  `coordinated_operons()`, `call_metadata()`, `show()`, and `as.data.frame()`.
- Bundled lightweight curated HMM role manifests (including `HH_YknX`
  `PF25982.2`), three reference loci, executable CLI runner
  (`inst/scripts/run_rippcall.R`), Nextflow DSL2 workflow (`inst/nextflow/`),
  and MetaCentrum PBS Pro HPC profile.
