#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(optparse)
    library(BiocParallel)
    library(RiPPcall)
})

option_list <- list(
    optparse::make_option(
        c("-s", "--sample_sheet"),
        type = "character",
        default = NULL,
        help = "Path to CSV/TSV sample sheet (genome_id,fasta_path,gff_path,faa_path,domtblout_path)."
    ),
    optparse::make_option(
        c("--fasta_dir"),
        type = "character",
        default = NULL,
        help = "Directory containing nucleotide FASTA assemblies (.fa/.fna/.fasta)."
    ),
    optparse::make_option(
        c("--gff_dir"),
        type = "character",
        default = NULL,
        help = "Directory containing Prodigal GFF3 files (.gff)."
    ),
    optparse::make_option(
        c("--faa_dir"),
        type = "character",
        default = NULL,
        help = "Directory containing Prodigal protein FASTA files (.faa)."
    ),
    optparse::make_option(
        c("--domtblout_dir"),
        type = "character",
        default = NULL,
        help = "Directory containing HMMER hmmsearch --domtblout tables (*_domtblout.txt)."
    ),
    optparse::make_option(
        c("-o", "--output_dir"),
        type = "character",
        default = "rippcall_output",
        help = "Directory where output CSV/TSV/qs2 files will be written [default %default]."
    ),
    optparse::make_option(
        c("--skip_short_orf_scanners"),
        action = "store_true",
        default = FALSE,
        help = "Disable automatic P450 and ThiF anchor-triggered short-ORF motif scanners."
    ),
    optparse::make_option(
        c("--strict_all_three_nulls_only"),
        action = "store_true",
        default = FALSE,
        help = "Exclude composition-conditioned and single-observation calls from high-confidence output."
    ),
    optparse::make_option(
        c("-w", "--workers"),
        type = "integer",
        default = 1L,
        help = "Number of parallel worker processes via BiocParallel [default %default]."
    ),
    optparse::make_option(
        c("--write_qs2"),
        type = "logical",
        default = TRUE,
        help = "Whether to write ripp_locus_result.qs2 when qs2 is available [default %default]."
    )
)

parser <- optparse::OptionParser(
    usage = "%prog [options]",
    option_list = option_list,
    description = "Run RiPPcall precursor discovery and multi-precursor operon coordination."
)
parsed_opts <- optparse::parse_args(parser)

sample_sheet_tbl <- if (!is.null(parsed_opts[["sample_sheet"]])) {
    sheet_path <- parsed_opts[["sample_sheet"]]
    if (!file.exists(sheet_path)) {
        stop("Sample sheet file does not exist: ", sheet_path)
    }
    if (grepl("\\.tsv$", sheet_path, ignore.case = TRUE)) {
        readr::read_tsv(sheet_path, show_col_types = FALSE)
    } else {
        readr::read_csv(sheet_path, show_col_types = FALSE)
    }
} else {
    dir_args <- c(
        parsed_opts[["fasta_dir"]],
        parsed_opts[["gff_dir"]],
        parsed_opts[["faa_dir"]],
        parsed_opts[["domtblout_dir"]]
    )
    if (any(vapply(dir_args, is.null, logical(1L)))) {
        optparse::print_help(parser)
        stop(
            "Provide either --sample_sheet or all four directory flags ",
            "(--fasta_dir, --gff_dir, --faa_dir, --domtblout_dir)."
        )
    }
    build_sample_sheet(
        fasta_dir = parsed_opts[["fasta_dir"]],
        gff_dir = parsed_opts[["gff_dir"]],
        faa_dir = parsed_opts[["faa_dir"]],
        domtblout_dir = parsed_opts[["domtblout_dir"]]
    )
}

worker_count <- max(1L, as.integer(parsed_opts[["workers"]]))
bp_backend <- if (worker_count > 1L && .Platform$OS.type == "unix") {
    BiocParallel::MulticoreParam(workers = worker_count)
} else {
    BiocParallel::SerialParam()
}

ripp_locus_result <- call_ripp_loci(
    sample_sheet = sample_sheet_tbl,
    hmm_manifest = load_default_hmm_manifest(),
    run_short_orf_motif_scanners = !isTRUE(parsed_opts[["skip_short_orf_scanners"]]),
    strict_all_three_nulls_only = isTRUE(parsed_opts[["strict_all_three_nulls_only"]]),
    bp_param = bp_backend
)

export_ripp_calls(
    ripp_locus = ripp_locus_result,
    output_dir = parsed_opts[["output_dir"]],
    write_qs2 = isTRUE(parsed_opts[["write_qs2"]])
)

show(ripp_locus_result)
