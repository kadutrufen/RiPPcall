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
