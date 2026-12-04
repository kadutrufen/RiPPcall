#' Access All Scored Candidate ORFs from a RiPPLocus Object
#'
#' @param ripp_locus A \code{\linkS4class{RiPPLocus}} object.
#' @return A \code{\link[GenomicRanges]{GRanges}} object of all evaluated
#'     candidates.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' ripp_locus <- call_ripp_loci(sample_sheet)
#' all_candidates(ripp_locus)
#' @export
setGeneric(
    "all_candidates",
    function(ripp_locus) standardGeneric("all_candidates")
)

#' @describeIn all_candidates Extract all scored candidates slot.
#' @export
setMethod(
    "all_candidates",
    "RiPPLocus",
    function(ripp_locus) methods::slot(ripp_locus, "all_candidates")
)

#' Access High-Confidence Precursor Calls from a RiPPLocus Object
#'
#' @param ripp_locus A \code{\linkS4class{RiPPLocus}} object.
#' @return A \code{\link[GenomicRanges]{GRanges}} object combining core and
#'     automatic short-ORF motif precursor calls.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' ripp_locus <- call_ripp_loci(sample_sheet)
#' high_confidence_precursors(ripp_locus)
#' @export
setGeneric(
    "high_confidence_precursors",
    function(ripp_locus) standardGeneric("high_confidence_precursors")
)

#' @describeIn high_confidence_precursors Extract unified high-confidence calls.
#' @export
setMethod(
    "high_confidence_precursors",
    "RiPPLocus",
    function(ripp_locus) {
        methods::slot(ripp_locus, "high_confidence_precursors")
    }
)

#' Access Core Precursor Calls from a RiPPLocus Object
#'
#' @param ripp_locus A \code{\linkS4class{RiPPLocus}} object.
#' @return A \code{\link[GenomicRanges]{GRanges}} object of core precursor
#'     calls.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' ripp_locus <- call_ripp_loci(sample_sheet)
#' core_precursors(ripp_locus)
#' @export
setGeneric(
    "core_precursors",
    function(ripp_locus) standardGeneric("core_precursors")
)

#' @describeIn core_precursors Extract core precursor calls slot.
#' @export
setMethod(
    "core_precursors",
    "RiPPLocus",
    function(ripp_locus) methods::slot(ripp_locus, "core_precursors")
)

#' Access Anchor-Triggered Short-ORF Motif Calls from a RiPPLocus Object
#'
#' @param ripp_locus A \code{\linkS4class{RiPPLocus}} object.
#' @return A \code{\link[GenomicRanges]{GRanges}} object of P450 and ThiF
#'     anchor-triggered ultra-short-ORF motif calls.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' ripp_locus <- call_ripp_loci(sample_sheet)
#' short_orf_motif_calls(ripp_locus)
#' @export
setGeneric(
    "short_orf_motif_calls",
    function(ripp_locus) standardGeneric("short_orf_motif_calls")
)

#' @describeIn short_orf_motif_calls Extract short-ORF motif calls slot.
#' @export
setMethod(
    "short_orf_motif_calls",
    "RiPPLocus",
    function(ripp_locus) methods::slot(ripp_locus, "short_orf_motif_calls")
)

#' Access Exploratory Candidate Hypotheses from a RiPPLocus Object
#'
#' @param ripp_locus A \code{\linkS4class{RiPPLocus}} object.
#' @return A \code{\link[GenomicRanges]{GRanges}} object of sub-threshold
#'     exploratory candidate hypotheses.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' ripp_locus <- call_ripp_loci(sample_sheet)
#' exploratory_hypotheses(ripp_locus)
#' @export
setGeneric(
    "exploratory_hypotheses",
    function(ripp_locus) standardGeneric("exploratory_hypotheses")
)

#' @describeIn exploratory_hypotheses Extract exploratory hypotheses slot.
#' @export
setMethod(
    "exploratory_hypotheses",
    "RiPPLocus",
    function(ripp_locus) methods::slot(ripp_locus, "exploratory_hypotheses")
)

#' Access Coordinated Multi-Precursor Operons from a RiPPLocus Object
#'
#' @param ripp_locus A \code{\linkS4class{RiPPLocus}} object.
#' @return A \code{\link[GenomicRanges]{GRanges}} object of merged 20-kb
#'     genomic regions with four-pillar coordination classifications.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' ripp_locus <- call_ripp_loci(sample_sheet)
#' coordinated_operons(ripp_locus)
#' @export
setGeneric(
    "coordinated_operons",
    function(ripp_locus) standardGeneric("coordinated_operons")
)

#' @describeIn coordinated_operons Extract coordinated operons slot.
#' @export
setMethod(
    "coordinated_operons",
    "RiPPLocus",
    function(ripp_locus) methods::slot(ripp_locus, "coordinated_operons")
)

#' Access Run Metadata and Checksums from a RiPPLocus Object
#'
#' @param ripp_locus A \code{\linkS4class{RiPPLocus}} object.
#' @return A named \code{list} of package metadata and SHA-256 contract hashes.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' ripp_locus <- call_ripp_loci(sample_sheet)
#' call_metadata(ripp_locus)
#' @export
setGeneric(
    "call_metadata",
    function(ripp_locus) standardGeneric("call_metadata")
)

#' @describeIn call_metadata Extract call metadata slot.
#' @export
setMethod(
    "call_metadata",
    "RiPPLocus",
    function(ripp_locus) methods::slot(ripp_locus, "call_metadata")
)

#' Display Summary of a RiPPLocus Object
#'
#' @param object A \code{\linkS4class{RiPPLocus}} object.
#' @return Invisibly returns \code{object}.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' ripp_locus <- call_ripp_loci(sample_sheet)
#' show(ripp_locus)
#' @export
setMethod(
    "show",
    "RiPPLocus",
    function(object) {
        operon_ranges <- coordinated_operons(object)
        coord_count <- 0L
        if (length(operon_ranges) > 0L) {
            coord_flags <- S4Vectors::mcols(operon_ranges)[[
                "is_coordinated_multi_precursor"
            ]]
            coord_count <- sum(coord_flags %in% TRUE, na.rm = TRUE)
        }
        meta_info <- call_metadata(object)
        genome_total <- meta_info[["genome_count"]]
        if (is.null(genome_total)) {
            genome_total <- NA_integer_
        }
        summary_lines <- c(
            sprintf("RiPPLocus object (%s assemblies)", genome_total),
            sprintf(
                "  All evaluated candidates     : %d",
                length(all_candidates(object))
            ),
            sprintf(
                "  High-confidence precursors   : %d",
                length(high_confidence_precursors(object))
            ),
            sprintf(
                "    - Core scoring precursors  : %d",
                length(core_precursors(object))
            ),
            sprintf(
                "    - Short-ORF motif calls    : %d",
                length(short_orf_motif_calls(object))
            ),
            sprintf(
                "  Exploratory hypotheses       : %d",
                length(exploratory_hypotheses(object))
            ),
            sprintf(
                "  20-kb precursor loci         : %d (%d coordinated multi)",
                length(operon_ranges),
                coord_count
            )
        )
        writeLines(summary_lines)
        invisible(object)
    }
)

#' Coerce a RiPPLocus Slot to a Base Data Frame
#'
#' @param x A \code{\linkS4class{RiPPLocus}} object.
#' @param row.names Optional character vector of row names.
#' @param optional Logical passed to \code{as.data.frame}.
#' @param slot_name Character string naming which \code{GRanges} slot to
#'     convert; one of \code{"high_confidence_precursors"},
#'     \code{"all_candidates"}, \code{"core_precursors"},
#'     \code{"short_orf_motif_calls"}, \code{"exploratory_hypotheses"}, or
#'     \code{"coordinated_operons"}.
#' @param ... Additional arguments passed to \code{as.data.frame}.
#' @return A \code{data.frame} combining genomic coordinates and metadata
#'     columns.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' ripp_locus <- call_ripp_loci(sample_sheet)
#' head(as.data.frame(ripp_locus))
#' @export
setMethod(
    "as.data.frame",
    "RiPPLocus",
    function(
        x,
        row.names = NULL,
        optional = FALSE,
        slot_name = "high_confidence_precursors",
        ...
    ) {
        allowed_slots <- c(
            "high_confidence_precursors",
            "all_candidates",
            "core_precursors",
            "short_orf_motif_calls",
            "exploratory_hypotheses",
            "coordinated_operons"
        )
        selected_slot <- match.arg(slot_name, allowed_slots)
        target_ranges <- methods::slot(x, selected_slot)
        if (length(target_ranges) == 0L) {
            return(data.frame())
        }
        coord_frame <- data.frame(
            seqnames = as.character(GenomeInfoDb::seqnames(target_ranges)),
            start = as.integer(BiocGenerics::start(target_ranges)),
            end = as.integer(BiocGenerics::end(target_ranges)),
            strand = as.character(BiocGenerics::strand(target_ranges)),
            stringsAsFactors = FALSE
        )
        meta_frame <- as.data.frame(
            S4Vectors::mcols(target_ranges),
            stringsAsFactors = FALSE
        )
        combined_frame <- cbind(coord_frame, meta_frame)
        if (!is.null(row.names)) {
            rownames(combined_frame) <- row.names
        }
        combined_frame
    }
)
