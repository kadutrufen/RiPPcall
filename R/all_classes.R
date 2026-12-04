valid_confidence_categories <- function() {
    c(
        "high_confidence_core",
        "high_confidence_short_orf_motif",
        "exploratory_hypothesis",
        "rejected"
    )
}

validate_ripp_locus <- function(object) {
    validation_errors <- character()
    granges_slot_names <- c(
        "all_candidates",
        "high_confidence_precursors",
        "core_precursors",
        "short_orf_motif_calls",
        "exploratory_hypotheses",
        "coordinated_operons"
    )

    for (slot_name in granges_slot_names) {
        slot_value <- methods::slot(object, slot_name)
        if (!methods::is(slot_value, "GRanges")) {
            validation_errors <- c(
                validation_errors,
                sprintf("Slot '%s' must be a GRanges object.", slot_name)
            )
        }
    }

    all_cand_ranges <- methods::slot(object, "all_candidates")
    if (length(all_cand_ranges) > 0L) {
        cand_meta <- S4Vectors::mcols(all_cand_ranges)
        if (!"confidence_category" %in% names(cand_meta)) {
            validation_errors <- c(
                validation_errors,
                "Slot 'all_candidates' must contain 'confidence_category'."
            )
        } else {
            observed_categories <- unique(
                as.character(cand_meta[["confidence_category"]])
            )
            unknown_categories <- setdiff(
                observed_categories,
                valid_confidence_categories()
            )
            if (length(unknown_categories) > 0L) {
                validation_errors <- c(
                    validation_errors,
                    sprintf(
                        "Invalid confidence_category value(s): %s",
                        paste(unknown_categories, collapse = ", ")
                    )
                )
            }
        }
    }

    if (length(validation_errors) == 0L) {
        return(TRUE)
    }
    validation_errors
}

#' S4 Container for Anchor-Guided Bacterial RiPP Calling Results
#'
#' Stores all candidate precursor open reading frames (ORFs), confidence-filtered
#' precursor calls, exploratory candidate hypotheses, and merged 20-kb
#' coordinated multi-precursor operons returned by \code{\link{call_ripp_loci}}.
#'
#' @slot all_candidates A \code{\link[GenomicRanges]{GRanges}} object containing
#'     every candidate ORF evaluated across input assemblies together with
#'     deterministic \code{candidate_sha256_id}, provenance flags, Shine-Dalgarno
#'     ribosome binding site scores, and confidence classification.
#' @slot high_confidence_precursors A \code{\link[GenomicRanges]{GRanges}}
#'     object containing the unified high-confidence production calls
#'     (\code{"high_confidence_core"} and
#'     \code{"high_confidence_short_orf_motif"}).
#' @slot core_precursors A \code{\link[GenomicRanges]{GRanges}} object with the
#'     \code{"high_confidence_core"} subset.
#' @slot short_orf_motif_calls A \code{\link[GenomicRanges]{GRanges}} object
#'     with the \code{"high_confidence_short_orf_motif"} subset discovered by
#'     automatic anchor-triggered P450 and ThiF motif scanners.
#' @slot exploratory_hypotheses A \code{\link[GenomicRanges]{GRanges}} object
#'     with sub-threshold \code{"exploratory_hypothesis"} candidates stratified by
#'     \code{exploratory_evidence_category}.
#' @slot coordinated_operons A \code{\link[GenomicRanges]{GRanges}} object
#'     describing 20-kb merged genomic loci evaluated by the four-pillar
#'     multi-precursor coordination engine.
#' @slot call_metadata A named \code{list} containing package version,
#'     rule-contract checksum, HMM manifest checksum, run parameters, and input
#'     genome count.
#'
#' @return A validated \code{RiPPLocus} S4 object.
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
#'
#' @exportClass RiPPLocus
#' @import methods
#' @import GenomicRanges
#' @importFrom BiocGenerics start end strand width
#' @importFrom GenomeInfoDb seqnames seqlevels
#' @importFrom IRanges IRanges
#' @importFrom S4Vectors mcols mcols<- DataFrame queryHits subjectHits
setClass(
    Class = "RiPPLocus",
    slots = c(
        all_candidates = "GRanges",
        high_confidence_precursors = "GRanges",
        core_precursors = "GRanges",
        short_orf_motif_calls = "GRanges",
        exploratory_hypotheses = "GRanges",
        coordinated_operons = "GRanges",
        call_metadata = "list"
    ),
    prototype = list(
        all_candidates = GenomicRanges::GRanges(),
        high_confidence_precursors = GenomicRanges::GRanges(),
        core_precursors = GenomicRanges::GRanges(),
        short_orf_motif_calls = GenomicRanges::GRanges(),
        exploratory_hypotheses = GenomicRanges::GRanges(),
        coordinated_operons = GenomicRanges::GRanges(),
        call_metadata = list()
    ),
    validity = validate_ripp_locus
)
