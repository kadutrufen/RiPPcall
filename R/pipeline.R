candidate_table_to_granges <- function(cand_tbl) {
    if (nrow(cand_tbl) == 0L) {
        return(GenomicRanges::GRanges())
    }
    meta_cols <- setdiff(
        colnames(cand_tbl),
        c("seqnames", "start", "end", "strand")
    )
    meta_frame <- as.data.frame(
        cand_tbl[, meta_cols, drop = FALSE],
        stringsAsFactors = FALSE
    )
    GenomicRanges::GRanges(
        seqnames = as.character(cand_tbl[["seqnames"]]),
        ranges = IRanges::IRanges(
            start = as.integer(cand_tbl[["start"]]),
            end = as.integer(cand_tbl[["end"]])
        ),
        strand = as.character(cand_tbl[["strand"]]),
        S4Vectors::DataFrame(meta_frame)
    )
}

compute_yknx_efflux_flag <- function(scored_core, domtbl_table, hmm_manifest) {
    if (nrow(scored_core) == 0L) {
        return(logical())
    }
    efflux_tbl <- hmm_manifest[["efflux_adaptors"]]
    sig_domtbl <- domtbl_table[
        domtbl_table[["evalue_full"]] < efflux_tbl[["max_evalue"]][1L],
        ,
        drop = FALSE
    ]
    efflux_mask <- (sig_domtbl[["query_name"]] %in%
        efflux_tbl[["query_name"]]) &
        (sig_domtbl[["hmm_coverage"]] >= efflux_tbl[["min_hmm_coverage"]][1L]) &
        (sig_domtbl[["target_length_aa"]] >=
            efflux_tbl[["min_protein_length_aa"]][1L])
    efflux_uuids <- unique(sig_domtbl[["protein_uuid"]][efflux_mask])

    (scored_core[["is_high_confidence"]] %in% TRUE) &
        (scored_core[["anchor_role"]] == "accessory_c39_rre_seeded") &
        (scored_core[["nearest_anchor_uuid"]] %in% efflux_uuids)
}

align_and_bind_candidate_tables <- function(core_tbl, motif_tbl) {
    if (nrow(core_tbl) == 0L && nrow(motif_tbl) == 0L) {
        return(tibble::tibble())
    }
    if (nrow(motif_tbl) == 0L) {
        return(core_tbl)
    }
    if (nrow(core_tbl) == 0L) {
        return(motif_tbl)
    }
    dplyr::bind_rows(core_tbl, motif_tbl)
}

#' Call Bacterial RiPP Precursors and Coordinated Operons End-to-End
#'
#' Top-level entry point executing HMMER/Prodigal input loading, anchored
#' Stage-1 extraction and six-frame short-ORF rescue, core precursor calling,
#' automatic anchor-triggered P450 and ThiF ultra-short-ORF motif scanning, and
#' four-pillar multi-precursor operon coordination.
#'
#' @param sample_sheet A \code{data.frame} or \code{tibble} created by
#'     \code{\link{build_sample_sheet}} containing columns \code{genome_id},
#'     \code{fasta_path}, \code{gff_path}, \code{faa_path}, and
#'     \code{domtblout_path}.
#' @param hmm_manifest A manifest list returned by
#'     \code{\link{load_default_hmm_manifest}}.
#' @param run_short_orf_motif_scanners Logical; run the three automatic
#'     anchor-triggered P450 and ThiF ultra-short-ORF motif scanners
#'     (default \code{TRUE}).
#' @param strict_all_three_nulls_only Logical; when \code{TRUE}, restricts
#'     high-confidence calls to rules passing all three permutation nulls
#'     without composition conditioning or single-observation monitoring
#'     (default \code{FALSE}).
#' @param bp_param A \code{\link[BiocParallel]{BiocParallelParam}} backend
#'     controlling parallel execution (default
#'     \code{\link[BiocParallel]{SerialParam}()}).
#'
#' @return A validated \code{\linkS4class{RiPPLocus}} S4 object.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' ripp_locus <- call_ripp_loci(sample_sheet)
#' ripp_locus
#' @export
call_ripp_loci <- function(
    sample_sheet,
    hmm_manifest = load_default_hmm_manifest(),
    run_short_orf_motif_scanners = TRUE,
    strict_all_three_nulls_only = FALSE,
    bp_param = BiocParallel::SerialParam()
) {
    loaded_inputs <- load_genome_inputs(
        sample_sheet = sample_sheet,
        max_evalue = 1e-2,
        bp_param = bp_param
    )

    raw_candidates <- extract_anchored_candidates(
        loaded_inputs = loaded_inputs,
        hmm_manifest = hmm_manifest,
        bp_param = bp_param
    )
    scored_core <- call_precursors(
        candidate_table = raw_candidates,
        loaded_inputs = loaded_inputs,
        hmm_manifest = hmm_manifest,
        strict_all_three_nulls_only = strict_all_three_nulls_only
    )
    if (nrow(scored_core) > 0L) {
        scored_core[["evidence_yknx_efflux_adaptor_route"]] <-
            compute_yknx_efflux_flag(
                scored_core = scored_core,
                domtbl_table = loaded_inputs[["domtbl"]],
                hmm_manifest = hmm_manifest
            )
    }

    short_orf_hits <- if (run_short_orf_motif_scanners) {
        scan_anchor_triggered_short_orfs(
            loaded_inputs = loaded_inputs,
            hmm_manifest = hmm_manifest,
            strict_all_three_nulls_only = strict_all_three_nulls_only
        )
    } else {
        empty_short_orf_calls_table()
    }

    combined_tbl <- align_and_bind_candidate_tables(scored_core, short_orf_hits)
    hc_mask <- if (nrow(combined_tbl) > 0L) {
        combined_tbl[["confidence_category"]] %in%
            c("high_confidence_core", "high_confidence_short_orf_motif")
    } else {
        logical()
    }
    core_mask <- if (nrow(combined_tbl) > 0L) {
        combined_tbl[["confidence_category"]] == "high_confidence_core"
    } else {
        logical()
    }
    motif_mask <- if (nrow(combined_tbl) > 0L) {
        combined_tbl[["confidence_category"]] ==
            "high_confidence_short_orf_motif"
    } else {
        logical()
    }
    exp_mask <- if (nrow(combined_tbl) > 0L) {
        combined_tbl[["confidence_category"]] == "exploratory_hypothesis"
    } else {
        logical()
    }

    hc_tbl <- if (any(hc_mask)) {
        combined_tbl[hc_mask, , drop = FALSE]
    } else {
        tibble::tibble()
    }
    operons_gr <- call_multi_precursors(
        high_confidence_table = hc_tbl,
        loaded_inputs = loaded_inputs,
        hmm_manifest = hmm_manifest
    )

    pkg_ver <- tryCatch(
        as.character(utils::packageVersion("RiPPcall")),
        error = function(err) "0.99.0"
    )
    contract_string <- paste(
        "RiPPcall_V11_Contract",
        hmm_manifest[["manifest_checksum"]],
        as.character(run_short_orf_motif_scanners),
        as.character(strict_all_three_nulls_only),
        sep = "|"
    )
    meta_list <- list(
        package_version = pkg_ver,
        rule_contract_checksum = as.character(openssl::sha256(contract_string)),
        hmm_manifest_checksum = hmm_manifest[["manifest_checksum"]],
        genome_count = nrow(loaded_inputs[["sample_sheet"]]),
        run_parameters = list(
            run_short_orf_motif_scanners = isTRUE(run_short_orf_motif_scanners),
            strict_all_three_nulls_only = isTRUE(strict_all_three_nulls_only)
        )
    )

    methods::new(
        "RiPPLocus",
        all_candidates = candidate_table_to_granges(combined_tbl),
        high_confidence_precursors = candidate_table_to_granges(hc_tbl),
        core_precursors = candidate_table_to_granges(
            if (any(core_mask)) {
                combined_tbl[core_mask, , drop = FALSE]
            } else {
                tibble::tibble()
            }
        ),
        short_orf_motif_calls = candidate_table_to_granges(
            if (any(motif_mask)) {
                combined_tbl[motif_mask, , drop = FALSE]
            } else {
                tibble::tibble()
            }
        ),
        exploratory_hypotheses = candidate_table_to_granges(
            if (any(exp_mask)) {
                combined_tbl[exp_mask, , drop = FALSE]
            } else {
                tibble::tibble()
            }
        ),
        coordinated_operons = operons_gr,
        call_metadata = meta_list
    )
}

#' Export RiPPcall Results to Clean Delimited Tables and Optional qs2 Cache
#'
#' Writes standardized outputs (\code{high_confidence_precursors.csv},
#' \code{exploratory_hypotheses.csv},
#' \code{coordinated_multi_precursor_operons.csv}, \code{call_summary.tsv},
#' and optionally \code{ripp_locus_result.qs2}) to \code{output_dir}.
#'
#' @param ripp_locus A \code{\linkS4class{RiPPLocus}} object returned by
#'     \code{\link{call_ripp_loci}}.
#' @param output_dir Output directory path (created recursively if absent).
#' @param write_qs2 Logical; serialize the full \code{RiPPLocus} object to
#'     \code{ripp_locus_result.qs2} when \code{qs2} is installed (default
#'     \code{TRUE}).
#'
#' @return Invisibly returns a named character vector of written file paths.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' ripp_locus <- call_ripp_loci(sample_sheet)
#' out_dir <- tempfile("rippcall_export_")
#' export_ripp_calls(ripp_locus, out_dir, write_qs2 = FALSE)
#' @export
export_ripp_calls <- function(ripp_locus, output_dir, write_qs2 = TRUE) {
    if (!methods::is(ripp_locus, "RiPPLocus")) {
        stop("ripp_locus must be a RiPPLocus object.")
    }
    if (!dir.exists(output_dir)) {
        dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    }

    hc_frame <- as.data.frame(
        ripp_locus,
        slot_name = "high_confidence_precursors"
    )
    exp_frame <- as.data.frame(
        ripp_locus,
        slot_name = "exploratory_hypotheses"
    )
    op_frame <- as.data.frame(
        ripp_locus,
        slot_name = "coordinated_operons"
    )

    hc_path <- file.path(output_dir, "high_confidence_precursors.csv")
    exp_path <- file.path(output_dir, "exploratory_hypotheses.csv")
    op_path <- file.path(output_dir, "coordinated_multi_precursor_operons.csv")
    sum_path <- file.path(output_dir, "call_summary.tsv")

    readr::write_csv(hc_frame, hc_path)
    readr::write_csv(exp_frame, exp_path)
    readr::write_csv(op_frame, op_path)

    meta_info <- call_metadata(ripp_locus)
    coord_total <- if (nrow(op_frame) > 0L) {
        sum(op_frame[["is_coordinated_multi_precursor"]] %in% TRUE)
    } else {
        0L
    }
    summary_tbl <- tibble::tibble(
        package_version = meta_info[["package_version"]],
        rule_contract_checksum = meta_info[["rule_contract_checksum"]],
        hmm_manifest_checksum = meta_info[["hmm_manifest_checksum"]],
        genome_count = as.integer(meta_info[["genome_count"]]),
        all_candidates_count = length(all_candidates(ripp_locus)),
        high_confidence_count = nrow(hc_frame),
        core_precursors_count = length(core_precursors(ripp_locus)),
        short_orf_motif_count = length(short_orf_motif_calls(ripp_locus)),
        exploratory_hypotheses_count = nrow(exp_frame),
        merged_20kb_loci_count = nrow(op_frame),
        coordinated_multi_precursor_count = as.integer(coord_total)
    )
    readr::write_tsv(summary_tbl, sum_path)

    written_paths <- c(
        high_confidence_precursors = hc_path,
        exploratory_hypotheses = exp_path,
        coordinated_multi_precursor_operons = op_path,
        call_summary = sum_path
    )

    if (write_qs2 && requireNamespace("qs2", quietly = TRUE)) {
        qs2_path <- file.path(output_dir, "ripp_locus_result.qs2")
        qs2::qs_save(ripp_locus, qs2_path)
        written_paths <- c(written_paths, ripp_locus_result = qs2_path)
    }

    invisible(written_paths)
}
