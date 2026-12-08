extract_prodigal_attribute <- function(attr_column, attribute_key) {
    pattern_str <- paste0("(?:^|;)", attribute_key, "=([^;]+)")
    extracted_matrix <- stringr::str_match(attr_column, pattern_str)
    extracted_matrix[, 2L]
}

#' Build a Validated Multi-Assembly Input Sample Sheet
#'
#' Scans directories of genome FASTA files, Prodigal GFF3 annotations, Prodigal
#' protein FASTA translations (\code{.faa}), and HMMER \code{--domtblout}
#' tables, pairing files cleanly by explicit filename stem so multi-contig
#' genome identifiers remain exact.
#'
#' @param fasta_dir Directory containing nucleotide FASTA assemblies
#'     (\code{.fa}, \code{.fna}, or \code{.fasta}).
#' @param gff_dir Directory containing Prodigal GFF3 files (\code{.gff}).
#' @param faa_dir Directory containing Prodigal amino-acid FASTA files
#'     (\code{.faa}).
#' @param domtblout_dir Directory containing HMMER domain tables
#'     (\code{*_domtblout.txt}).
#' @param genome_ids Optional character vector restricting the sample sheet to
#'     specific assembly identifiers.
#'
#' @return A \code{\link[tibble]{tibble}} with columns \code{genome_id},
#'     \code{fasta_path}, \code{gff_path}, \code{faa_path}, and
#'     \code{domtblout_path}.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' sample_sheet
#' @export
build_sample_sheet <- function(
    fasta_dir,
    gff_dir,
    faa_dir,
    domtblout_dir,
    genome_ids = NULL
) {
    input_dirs <- c(fasta_dir, gff_dir, faa_dir, domtblout_dir)
    missing_dirs <- input_dirs[!dir.exists(input_dirs)]
    if (length(missing_dirs) > 0L) {
        stop(
            "Input directory does not exist: ",
            paste(missing_dirs, collapse = ", ")
        )
    }

    fasta_files <- list.files(
        fasta_dir,
        pattern = "\\.(fa|fna|fasta)$",
        full.names = TRUE
    )
    gff_files <- list.files(gff_dir, pattern = "\\.gff$", full.names = TRUE)
    faa_files <- list.files(faa_dir, pattern = "\\.faa$", full.names = TRUE)
    domtbl_files <- list.files(
        domtblout_dir,
        pattern = "_domtblout\\.txt$",
        full.names = TRUE
    )

    fasta_map <- stats::setNames(
        fasta_files,
        stringr::str_remove(basename(fasta_files), "\\.(fa|fna|fasta)$")
    )
    gff_map <- stats::setNames(
        gff_files,
        stringr::str_remove(basename(gff_files), "\\.gff$")
    )
    faa_map <- stats::setNames(
        faa_files,
        stringr::str_remove(basename(faa_files), "\\.faa$")
    )
    domtbl_map <- stats::setNames(
        domtbl_files,
        stringr::str_remove(basename(domtbl_files), "_domtblout\\.txt$")
    )

    target_ids <- if (is.null(genome_ids)) {
        sort(names(fasta_map))
    } else {
        as.character(genome_ids)
    }
    if (length(target_ids) == 0L) {
        stop("No genome FASTA assemblies found in: ", fasta_dir)
    }

    missing_gff <- setdiff(target_ids, names(gff_map))
    missing_faa <- setdiff(target_ids, names(faa_map))
    missing_dom <- setdiff(target_ids, names(domtbl_map))
    missing_fa <- setdiff(target_ids, names(fasta_map))
    if (
        length(missing_fa) > 0L ||
        length(missing_gff) > 0L ||
        length(missing_faa) > 0L ||
        length(missing_dom) > 0L
    ) {
        stop(
            sprintf(
                "Incomplete inputs (fa=%d, gff=%d, faa=%d, dom=%d)",
                length(missing_fa),
                length(missing_gff),
                length(missing_faa),
                length(missing_dom)
            )
        )
    }

    tibble::tibble(
        genome_id = target_ids,
        fasta_path = unname(fasta_map[target_ids]),
        gff_path = unname(gff_map[target_ids]),
        faa_path = unname(faa_map[target_ids]),
        domtblout_path = unname(domtbl_map[target_ids])
    )
}

validate_sample_sheet <- function(sample_sheet) {
    required_columns <- c(
        "genome_id", "fasta_path", "gff_path", "faa_path", "domtblout_path"
    )
    missing_columns <- setdiff(required_columns, colnames(sample_sheet))
    if (length(missing_columns) > 0L) {
        stop(
            "sample_sheet missing required column(s): ",
            paste(missing_columns, collapse = ", ")
        )
    }
    sheet_tbl <- tibble::as_tibble(sample_sheet)
    for (col_name in required_columns) {
        sheet_tbl[[col_name]] <- as.character(sheet_tbl[[col_name]])
    }
    if (anyDuplicated(sheet_tbl[["genome_id"]])) {
        stop("sample_sheet contains duplicate genome_id values.")
    }
    path_columns <- c("fasta_path", "gff_path", "faa_path", "domtblout_path")
    for (path_col in path_columns) {
        bad_paths <- sheet_tbl[[path_col]][!file.exists(sheet_tbl[[path_col]])]
        if (length(bad_paths) > 0L) {
            stop(
                sprintf(
                    "Missing %s file(s), e.g. %s",
                    path_col,
                    bad_paths[1L]
                )
            )
        }
    }
    sheet_tbl
}

#' Parse a Prodigal GFF3 Annotation File into GenomicRanges
#'
#' Reads Prodigal CDS records into a \code{\link[GenomicRanges]{GRanges}}
#' object while preserving explicit assembly identifiers and constructing
#' standard \code{contig_orfnum} protein identifiers matching Prodigal FASTA
#' headers.
#'
#' @param gff_path Path to a Prodigal GFF3 file.
#' @param genome_id Optional explicit assembly identifier; defaults to the
#'     filename stem.
#'
#' @return A \code{\link[GenomicRanges]{GRanges}} object with metadata columns
#'     \code{gff_feature_id}, \code{protein_id}, \code{start_type}, and
#'     \code{genome_id}.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' gff_path <- file.path(example_root, "gff", "BGC0002640.gff")
#' parse_prodigal_gff(gff_path)
#' @export
parse_prodigal_gff <- function(gff_path, genome_id = NULL) {
    if (!file.exists(gff_path)) {
        stop("GFF file does not exist: ", gff_path)
    }
    resolved_genome_id <- if (is.null(genome_id)) {
        stringr::str_remove(basename(gff_path), "\\.gff$")
    } else {
        as.character(genome_id)
    }

    raw_lines <- readLines(gff_path, warn = FALSE)
    data_lines <- raw_lines[
        !stringr::str_starts(raw_lines, "#") & nzchar(raw_lines)
    ]
    if (length(data_lines) == 0L) {
        return(GenomicRanges::GRanges())
    }

    split_matrix <- stringr::str_split_fixed(data_lines, "\t", 9L)
    feature_attrs <- split_matrix[, 9L]
    feature_ids <- extract_prodigal_attribute(feature_attrs, "ID")
    start_types <- extract_prodigal_attribute(feature_attrs, "start_type")
    orf_suffix <- stringr::str_extract(feature_ids, "[0-9]+$")
    protein_ids <- paste0(split_matrix[, 1L], "_", orf_suffix)

    GenomicRanges::GRanges(
        seqnames = split_matrix[, 1L],
        ranges = IRanges::IRanges(
            start = as.integer(split_matrix[, 4L]),
            end = as.integer(split_matrix[, 5L])
        ),
        strand = split_matrix[, 7L],
        gff_feature_id = feature_ids,
        protein_id = protein_ids,
        start_type = start_types,
        genome_id = rep(resolved_genome_id, length(feature_ids))
    )
}

#' Parse a HMMER Domain Table (--domtblout) into a Tibble
#'
#' Parses HMMER \code{hmmsearch --domtblout} domain hits (protein target in
#' column 1, HMM profile query in column 4) while tagging every row with an
#' explicit \code{genome_id} and computing aligned profile HMM coverage
#' \code{hmm_coverage}. Throws an error if \code{hmmscan --domtblout} output
#' (which swaps target and query columns) is supplied instead.
#'
#' @param domtblout_path Path to a HMMER \code{hmmsearch --domtblout} text file.
#' @param genome_id Optional explicit assembly identifier; defaults to removing
#'     \code{_domtblout.txt} (or file extension) from the filename.
#' @param max_evalue Numeric full-sequence E-value cutoff retained on load
#'     (default \code{1e-2}).
#'
#' @return A \code{\link[tibble]{tibble}} containing standardized HMMER hit
#'     columns, \code{genome_id}, \code{protein_uuid}, and \code{hmm_coverage}.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' dom_path <- file.path(example_root, "domtblout", "BGC0002640_domtblout.txt")
#' parse_hmmer_domtblout(dom_path, genome_id = "BGC0002640")
#' @export
parse_hmmer_domtblout <- function(
    domtblout_path,
    genome_id = NULL,
    max_evalue = 1e-2
) {
    if (!file.exists(domtblout_path)) {
        stop("domtblout file does not exist: ", domtblout_path)
    }
    resolved_genome_id <- if (is.null(genome_id)) {
        stringr::str_remove(
            basename(domtblout_path),
            "(_domtblout)?\\.(txt|tsv|domtblout)$"
        )
    } else {
        as.character(genome_id)
    }

    empty_domtbl <- tibble::tibble(
        genome_id = character(),
        target_name = character(),
        target_acc = character(),
        target_length_aa = integer(),
        query_name = character(),
        query_acc = character(),
        query_length_hmm = integer(),
        evalue_full = numeric(),
        score_full = numeric(),
        i_evalue = numeric(),
        hmm_from = integer(),
        hmm_to = integer(),
        ali_from = integer(),
        ali_to = integer(),
        protein_uuid = character(),
        hmm_coverage = numeric()
    )

    raw_lines <- readLines(domtblout_path, warn = FALSE)
    if (any(grepl("^#\\s*Program:\\s*hmmscan\\b", raw_lines))) {
        stop(
            "Detected 'hmmscan --domtblout' output in '",
            basename(domtblout_path),
            "'. hmmscan swaps target and query columns; RiPPcall requires ",
            "'hmmsearch --domtblout' (protein target in column 1, HMM ",
            "profile query in column 4)."
        )
    }
    data_lines <- raw_lines[
        !stringr::str_starts(raw_lines, "#") & nzchar(raw_lines)
    ]
    if (length(data_lines) == 0L) {
        return(empty_domtbl)
    }

    squished_lines <- stringr::str_squish(data_lines)
    split_fields <- stringr::str_split_fixed(squished_lines, " ", 23L)
    if (ncol(split_fields) < 19L) {
        return(empty_domtbl)
    }

    raw_eval_strings <- split_fields[, 7L]
    valid_num_mask <- grepl(
        "^[+-]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][+-]?[0-9]+)?$",
        raw_eval_strings
    )
    evalues_full <- rep(NA_real_, length(raw_eval_strings))
    evalues_full[valid_num_mask] <- as.numeric(raw_eval_strings[valid_num_mask])
    keep_rows <- !is.na(evalues_full) & (evalues_full < max_evalue)
    if (!any(keep_rows)) {
        return(empty_domtbl)
    }

    kept_fields <- split_fields[keep_rows, , drop = FALSE]
    target_names <- kept_fields[, 1L]
    qlen_vals <- as.integer(kept_fields[, 6L])
    hmm_from_vals <- as.integer(kept_fields[, 16L])
    hmm_to_vals <- as.integer(kept_fields[, 17L])

    tibble::tibble(
        genome_id = rep(resolved_genome_id, nrow(kept_fields)),
        target_name = target_names,
        target_acc = kept_fields[, 2L],
        target_length_aa = as.integer(kept_fields[, 3L]),
        query_name = kept_fields[, 4L],
        query_acc = kept_fields[, 5L],
        query_length_hmm = qlen_vals,
        evalue_full = evalues_full[keep_rows],
        score_full = as.numeric(kept_fields[, 8L]),
        i_evalue = as.numeric(kept_fields[, 13L]),
        hmm_from = hmm_from_vals,
        hmm_to = hmm_to_vals,
        ali_from = as.integer(kept_fields[, 18L]),
        ali_to = as.integer(kept_fields[, 19L]),
        protein_uuid = paste0(resolved_genome_id, "::", target_names),
        hmm_coverage = pmin(
            1.0,
            (hmm_to_vals - hmm_from_vals + 1.0) / pmax(1.0, qlen_vals)
        )
    )
}

read_named_dna_set <- function(fasta_path) {
    dna_set <- Biostrings::readDNAStringSet(fasta_path)
    names(dna_set) <- stringr::str_extract(names(dna_set), "^\\S+")
    dna_set
}

read_named_aa_vector <- function(faa_path) {
    aa_set <- Biostrings::readAAStringSet(faa_path)
    if (length(aa_set) == 0L) {
        return(character())
    }
    prot_names <- stringr::str_extract(names(aa_set), "^\\S+")
    aa_chars <- stringr::str_remove(
        as.character(aa_set, use.names = FALSE),
        "\\*$"
    )
    stats::setNames(aa_chars, prot_names)
}

load_single_genome_input <- function(sheet_row, max_evalue = 1e-2) {
    current_genome_id <- sheet_row[["genome_id"]]
    prodigal_ranges <- parse_prodigal_gff(
        sheet_row[["gff_path"]],
        genome_id = current_genome_id
    )
    domtbl_table <- parse_hmmer_domtblout(
        sheet_row[["domtblout_path"]],
        genome_id = current_genome_id,
        max_evalue = max_evalue
    )
    aa_vector <- read_named_aa_vector(sheet_row[["faa_path"]])
    dna_set <- read_named_dna_set(sheet_row[["fasta_path"]])
    contig_lengths <- stats::setNames(
        as.integer(Biostrings::width(dna_set)),
        names(dna_set)
    )

    list(
        genome_id = current_genome_id,
        fasta_path = sheet_row[["fasta_path"]],
        gff_path = sheet_row[["gff_path"]],
        faa_path = sheet_row[["faa_path"]],
        domtblout_path = sheet_row[["domtblout_path"]],
        prodigal_ranges = prodigal_ranges,
        domtbl = domtbl_table,
        proteome_aa = aa_vector,
        contig_lengths = contig_lengths
    )
}

#' Load Multi-Assembly Genome Inputs Described by a Sample Sheet
#'
#' Reads Prodigal GFF3 coordinates, amino-acid translations, nucleotide contig
#' lengths, and HMMER \code{--domtblout} tables for every assembly listed in
#' \code{sample_sheet}.
#'
#' @param sample_sheet A \code{data.frame} or \code{tibble} created by
#'     \code{\link{build_sample_sheet}}.
#' @param max_evalue Numeric full-sequence E-value cutoff retained while parsing
#'     HMMER domain hits (default \code{1e-2}).
#' @param bp_param A \code{\link[BiocParallel]{BiocParallelParam}} backend
#'     controlling parallel input loading.
#'
#' @return A named \code{list} containing \code{sample_sheet},
#'     \code{per_genome}, \code{domtbl}, and \code{proteome_lookup}.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' loaded_inputs <- load_genome_inputs(sample_sheet)
#' nrow(loaded_inputs$domtbl)
#' @export
#' @importFrom BiocParallel bplapply SerialParam
load_genome_inputs <- function(
    sample_sheet,
    max_evalue = 1e-2,
    bp_param = BiocParallel::SerialParam()
) {
    validated_sheet <- validate_sample_sheet(sample_sheet)
    row_list <- lapply(
        seq_len(nrow(validated_sheet)),
        function(row_index) validated_sheet[row_index, , drop = FALSE]
    )
    loaded_list <- BiocParallel::bplapply(
        row_list,
        load_single_genome_input,
        max_evalue = max_evalue,
        BPPARAM = bp_param
    )
    names(loaded_list) <- validated_sheet[["genome_id"]]

    combined_domtbl <- dplyr::bind_rows(
        lapply(loaded_list, function(genome_entry) genome_entry[["domtbl"]])
    )
    proteome_chunks <- lapply(
        loaded_list,
        function(genome_entry) {
            aa_vec <- genome_entry[["proteome_aa"]]
            if (length(aa_vec) == 0L) {
                return(character())
            }
            stats::setNames(
                aa_vec,
                paste0(genome_entry[["genome_id"]], "::", names(aa_vec))
            )
        }
    )
    proteome_lookup <- unlist(unname(proteome_chunks), use.names = TRUE)
    if (is.null(proteome_lookup)) {
        proteome_lookup <- character()
    }

    list(
        sample_sheet = validated_sheet,
        per_genome = loaded_list,
        domtbl = combined_domtbl,
        proteome_lookup = proteome_lookup
    )
}
