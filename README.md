# RiPPcall

**Anchor-guided calling of bacterial RiPP precursors and coordinated multi-precursor operons**

`RiPPcall` is a Bioconductor-structured R package providing the frozen,
benchmark-validated bacterial RiPP precursor identification engine and four-pillar
multi-precursor coordination engine.

## Features

- **Scale-invariant biosynthetic anchor seeding:** Integrates canonical maturase
  profile HMMs, fused `Borosin_clasp` enzymes, precursor-HMM seeds, C39/RRE
  accessories, and the length- and coverage-gated `HH_YknX` (`PF25982.2`)
  bacteriocin efflux adaptor.
- **Six-frame translational rescue & RBS scoring:** Extracts unannotated short
  ORFs (20-110 aa) within +/-10 kb of strict maturases and scores 12-nt
  upstream Shine-Dalgarno sequences (`[-15..-4]`).
- **Automatic P450 and ThiF ultra-short-ORF motif scanners:** Enabled by default
  for cytochrome P450 (`TxtE`/`cycloAA_1`) biarylitide pentapeptides
  (`M[R/K/S/T]Y[L/F/Y]H`), ThiF microcin C7 heptapeptides (`MRX4N`), and
  ThiF-associated `EEN` microcins.
- **Pair-first multi-precursor operon coordination:** Evaluates merged 20-kb
  genomic loci across shared machinery, pairwise sequence similarity, cluster
  compactness, and precursor HMM support with a 5-kb region-fallback span cap
  and opposite-strand superfamily compatibility guard.
- **Bioconductor S4 container & HPC support:** Returns a clean `RiPPLocus`
  S4 object backed by `GenomicRanges`, plus an executable CLI runner
  (`inst/scripts/run_rippcall.R`) and Nextflow DSL2 pipeline (`inst/nextflow/`)
  supporting `local`, `docker`, `singularity`, and `metacentrum` PBS Pro
  profiles.

## Quick Start

```r
library(RiPPcall)

toy_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
sample_sheet <- build_sample_sheet(
    fasta_dir = file.path(toy_root, "fasta"),
    gff_dir = file.path(toy_root, "gff"),
    faa_dir = file.path(toy_root, "faa"),
    domtblout_dir = file.path(toy_root, "domtblout")
)

ripp_locus <- call_ripp_loci(sample_sheet)
high_confidence_precursors(ripp_locus)
coordinated_operons(ripp_locus)
```

## Command-Line & Nextflow / MetaCentrum HPC Execution

`RiPPcall` requires HMMER `hmmsearch --domtblout` domain tables (protein targets
in column 1, HMM profile queries in column 4); `hmmscan --domtblout` tables are
automatically rejected by `parse_hmmer_domtblout()` with an informative error.
The bundled Nextflow DSL2 workflow (`inst/nextflow/main.nf`) runs `prodigal` and
`hmmsearch` directly against a single plain `.hmm` file passed via `--hmm_db`.
For `-profile metacentrum` PBS Pro execution, pass `--conda_env_bin` to prepend
your cluster environment `bin/` directory to `PATH`:

```bash
nextflow run /path/to/RiPPcall/inst/nextflow/main.nf \
    -profile metacentrum \
    --fasta_glob "assemblies/*.fa" \
    --hmm_db /path/to/hmm_profiles/bacterial_ripp.hmm \
    --conda_env_bin /path/to/conda_env/bin \
    --output_dir rippcall_hpc_results
```
