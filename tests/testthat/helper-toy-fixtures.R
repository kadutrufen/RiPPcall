toy_example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
toy_sample_sheet <- build_sample_sheet(
    fasta_dir = file.path(toy_example_root, "fasta"),
    gff_dir = file.path(toy_example_root, "gff"),
    faa_dir = file.path(toy_example_root, "faa"),
    domtblout_dir = file.path(toy_example_root, "domtblout")
)
toy_loaded_inputs <- load_genome_inputs(toy_sample_sheet)
toy_hmm_manifest <- load_default_hmm_manifest()
toy_ripp_locus <- call_ripp_loci(toy_sample_sheet)
