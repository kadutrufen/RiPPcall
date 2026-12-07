short_orf_scanner_definitions <- function() {
    list(
        biarylitide_p450_pentapeptide = list(
            scanner_module = "biarylitide_p450_pentapeptide",
            anchor_group = "cytochrome_p450",
            dna_regex = paste0(
                "(?:ATG|GTG|TTG)(?:CG[ACGT]|AA[ACGT]|AG[ACGT]|TC[ACGT])",
                "TA[CT](?:CT[ACGT]|TT[ACGT]|TA[CT])CA[CT](?:TAA|TAG|TGA)"
            ),
            search_window_bp = 2000L,
            min_aa_len = 5L,
            max_aa_len = 5L,
            aa_post_regex = NULL,
            validation_status = "validated_all_three_nulls"
        ),
        microcin_c7_thif_heptapeptide = list(
            scanner_module = "microcin_c7_thif_heptapeptide",
            anchor_group = "thif",
            dna_regex = paste0(
                "(?:ATG|GTG|TTG)CG[ACGT](?:[ACGT]{3}){4}",
                "AA[CT](?:TAA|TAG|TGA)"
            ),
            search_window_bp = 500L,
            min_aa_len = 7L,
            max_aa_len = 7L,
            aa_post_regex = "^MR[A-Z]{4}N$",
            validation_status = "preliminary_single_observation_monitor"
        ),
        thif_associated_een_microcin = list(
            scanner_module = "thif_associated_een_microcin",
            anchor_group = "thif",
            dna_regex = paste0(
                "(?:ATG|GTG|TTG)(?:(?!(?:TAA|TAG|TGA))[ACGT]{3}){5,21}",
                "GA[AG]GA[AG]AA[CT](?:(?!(?:TAA|TAG|TGA))[ACGT]{3}){3,17}",
                "(?:TAA|TAG|TGA)"
            ),
            search_window_bp = 500L,
            min_aa_len = 20L,
            max_aa_len = 35L,
            aa_post_regex = "^[A-Z]{6,22}EEN[A-Z]{4,18}$",
            validation_status = "validated_all_three_nulls"
        )
    )
}

locate_dna_motif_windows <- function(window_str, dna_regex) {
    wrapped_regex <- paste0("(?=(", dna_regex, "))")
    match_obj <- gregexpr(wrapped_regex, window_str, perl = TRUE)[[1L]]
    if (length(match_obj) == 1L && match_obj[1L] == -1L) {
        return(matrix(
            integer(),
            ncol = 2L,
            dimnames = list(NULL, c("start", "end"))
        ))
    }
    cap_start <- as.integer(attr(match_obj, "capture.start")[, 1L])
    cap_len <- as.integer(attr(match_obj, "capture.length")[, 1L])
    cbind(start = cap_start, end = cap_start + cap_len - 1L)
}

scan_single_anchor_short_orf_hits <- function(
    genome_entry,
    anchor_prot_ids,
    scanner_spec
) {
    prodigal_ranges <- genome_entry[["prodigal_ranges"]]
    prod_pids <- S4Vectors::mcols(prodigal_ranges)[["protein_id"]]
    anchor_ranges <- prodigal_ranges[prod_pids %in% anchor_prot_ids]
    if (length(anchor_ranges) == 0L) {
        return(NULL)
    }

    dna_set <- read_named_dna_set(genome_entry[["fasta_path"]])
    rbs_upstream_bp <- 15L
    rbs_downstream_bp <- 4L
    hit_rows <- list()

    for (anchor_idx in seq_along(anchor_ranges)) {
        cur_anchor <- anchor_ranges[anchor_idx]
        contig_name <- as.character(GenomeInfoDb::seqnames(cur_anchor))
        anchor_strand <- as.character(BiocGenerics::strand(cur_anchor))
        anchor_pid <- S4Vectors::mcols(cur_anchor)[["protein_id"]]
        if (!contig_name %in% names(dna_set)) {
            next
        }

        contig_dna <- dna_set[[contig_name]]
        contig_len <- length(contig_dna)
        win_start <- max(
            1L,
            BiocGenerics::start(cur_anchor) - scanner_spec[["search_window_bp"]]
        )
        win_end <- min(
            contig_len,
            BiocGenerics::end(cur_anchor) + scanner_spec[["search_window_bp"]]
        )
        fwd_dna <- Biostrings::subseq(
            contig_dna, start = win_start, end = win_end
        )
        rev_dna <- Biostrings::reverseComplement(fwd_dna)
        contig_prod <- prodigal_ranges[
            as.character(GenomeInfoDb::seqnames(prodigal_ranges)) == contig_name
        ]

        oriented_pairs <- list(
            list(dna_seq = fwd_dna, strand_sign = "+"),
            list(dna_seq = rev_dna, strand_sign = "-")
        )
        for (orient_item in oriented_pairs) {
            win_str <- as.character(orient_item[["dna_seq"]])
            strand_sign <- orient_item[["strand_sign"]]
            matches <- locate_dna_motif_windows(
                win_str,
                scanner_spec[["dna_regex"]]
            )
            if (nrow(matches) == 0L) {
                next
            }

            for (match_idx in seq_len(nrow(matches))) {
                loc_start <- matches[match_idx, "start"]
                loc_end <- matches[match_idx, "end"]
                if (strand_sign == "+") {
                    g_start <- win_start + loc_start - 1L
                    g_end <- win_start + loc_end - 1L
                } else {
                    g_start <- win_end - loc_end + 1L
                    g_end <- win_end - loc_start + 1L
                }

                cand_gr <- GenomicRanges::GRanges(
                    seqnames = contig_name,
                    ranges = IRanges::IRanges(start = g_start, end = g_end),
                    strand = strand_sign
                )
                same_ov <- GenomicRanges::findOverlaps(
                    cand_gr, contig_prod,
                    ignore.strand = FALSE
                )
                if (length(same_ov) > 0L) {
                    next
                }

                coding_nt <- Biostrings::subseq(
                    orient_item[["dna_seq"]],
                    start = loc_start,
                    end = loc_end - 3L
                )
                aa_seq <- as.character(
                    Biostrings::translate(Biostrings::DNAStringSet(coding_nt))
                )
                substr(aa_seq, 1L, 1L) <- "M"
                if (stringr::str_detect(aa_seq, "\\*")) {
                    next
                }
                aa_len <- nchar(aa_seq)
                if (
                    aa_len < scanner_spec[["min_aa_len"]] ||
                        aa_len > scanner_spec[["max_aa_len"]]
                ) {
                    next
                }
                if (
                    !is.null(scanner_spec[["aa_post_regex"]]) &&
                        !stringr::str_detect(
                            aa_seq,
                            scanner_spec[["aa_post_regex"]]
                        )
                ) {
                    next
                }

                anchor_dist <- GenomicRanges::distance(
                    cand_gr, cur_anchor,
                    ignore.strand = TRUE
                )
                same_strand <- (strand_sign == anchor_strand)
                if (!same_strand || is.na(anchor_dist) || anchor_dist > 200L) {
                    next
                }

                upstream_seq <- if (
                    strand_sign == "+" && (g_start - rbs_upstream_bp) >= 1L
                ) {
                    stringr::str_to_upper(as.character(
                        Biostrings::subseq(
                            contig_dna,
                            start = g_start - rbs_upstream_bp,
                            end = g_start - rbs_downstream_bp
                        )
                    ))
                } else if (
                    strand_sign == "-" &&
                        (g_end + rbs_upstream_bp) <= contig_len
                ) {
                    stringr::str_to_upper(as.character(
                        Biostrings::reverseComplement(
                            Biostrings::subseq(
                                contig_dna,
                                start = g_end + rbs_downstream_bp,
                                end = g_end + rbs_upstream_bp
                            )
                        )
                    ))
                } else {
                    NA_character_
                }

                rbs_val <- if (!is.na(upstream_seq)) {
                    rbs_tbl <- score_shine_dalgarno_rbs(upstream_seq)
                    round(rbs_tbl[["rbs_score"]][1L], 3)
                } else {
                    0
                }
                if (rbs_val < 0.65) {
                    next
                }

                g_id <- genome_entry[["genome_id"]]
                mod_name <- scanner_spec[["scanner_module"]]
                hit_rows[[length(hit_rows) + 1L]] <- tibble::tibble(
                    genome_id = g_id,
                    protein_id = paste0(
                        "short_orf_", mod_name, "_", g_start, "_", g_end
                    ),
                    gff_feature_id = NA_character_,
                    candidate_uuid = paste0(
                        g_id, "::short_orf_motif::", contig_name, ":",
                        g_start, "-", g_end, ":", strand_sign
                    ),
                    prediction_source = "short_orf_motif_scanner",
                    start_type = "motif_scan",
                    seqnames = contig_name,
                    start = as.integer(g_start),
                    end = as.integer(g_end),
                    strand = strand_sign,
                    amino_acid_seq = aa_seq,
                    seq_length = as.integer(aa_len),
                    distance_to_anchor_bp = as.integer(anchor_dist),
                    nearest_anchor_id = anchor_pid,
                    anchor_role = "strict_maturase",
                    same_strand_as_anchor = TRUE,
                    upstream_seq = upstream_seq,
                    rbs_score = rbs_val,
                    rbs_bonus = if (rbs_val >= 0.70) 2L else 1L,
                    composite_score = NA_integer_,
                    confidence_category = "high_confidence_short_orf_motif",
                    exploratory_evidence_category = NA_character_,
                    statistical_validation_status =
                        scanner_spec[["validation_status"]],
                    is_high_confidence = TRUE,
                    evidence_precursor_hmm = FALSE,
                    evidence_precursor_hmm_class = "none",
                    evidence_precursor_hmm_corroborated = FALSE,
                    evidence_sequence_context_route = FALSE,
                    evidence_tandem_array_route = FALSE,
                    evidence_operon_coupled_route = FALSE,
                    evidence_paralog_rescue = FALSE,
                    evidence_wgk_rsam_six_frame_rescue = FALSE,
                    evidence_sagd_poly_cst_ctail_rescue = FALSE,
                    evidence_mbnc_methanobactin_rescue = FALSE,
                    evidence_compact_cys_rich_prodigal_rescue = FALSE,
                    evidence_yknx_efflux_adaptor_route = FALSE,
                    evidence_leader_core_arch = mod_name,
                    evidence_cleavage_motif = mod_name,
                    evidence_paralog_or_tandem_support = "singleton",
                    evidence_anchor_context = paste0(
                        "short_orf_scanner|same_strand|", anchor_dist, "bp"
                    ),
                    evidence_rbs_strength_class = "validated_short_orf_rbs",
                    evidence_genomic_integrity = "complete",
                    evidence_competing_domain_flag = "clean",
                    passes_specificity_conflict_filters = TRUE
                )
            }
        }
    }

    dplyr::bind_rows(hit_rows)
}

empty_short_orf_calls_table <- function() {
    tibble::tibble(
        candidate_sha256_id = character(),
        genome_id = character(),
        protein_id = character(),
        gff_feature_id = character(),
        candidate_uuid = character(),
        prediction_source = character(),
        start_type = character(),
        seqnames = character(),
        start = integer(),
        end = integer(),
        strand = character(),
        amino_acid_seq = character(),
        seq_length = integer(),
        distance_to_anchor_bp = integer(),
        nearest_anchor_id = character(),
        anchor_role = character(),
        same_strand_as_anchor = logical(),
        upstream_seq = character(),
        rbs_score = numeric(),
        rbs_bonus = integer(),
        composite_score = integer(),
        confidence_category = character(),
        exploratory_evidence_category = character(),
        statistical_validation_status = character(),
        is_high_confidence = logical(),
        evidence_precursor_hmm = logical(),
        evidence_precursor_hmm_class = character(),
        evidence_precursor_hmm_corroborated = logical(),
        evidence_sequence_context_route = logical(),
        evidence_tandem_array_route = logical(),
        evidence_operon_coupled_route = logical(),
        evidence_paralog_rescue = logical(),
        evidence_wgk_rsam_six_frame_rescue = logical(),
        evidence_sagd_poly_cst_ctail_rescue = logical(),
        evidence_mbnc_methanobactin_rescue = logical(),
        evidence_compact_cys_rich_prodigal_rescue = logical(),
        evidence_yknx_efflux_adaptor_route = logical(),
        evidence_leader_core_arch = character(),
        evidence_cleavage_motif = character(),
        evidence_paralog_or_tandem_support = character(),
        evidence_anchor_context = character(),
        evidence_rbs_strength_class = character(),
        evidence_genomic_integrity = character(),
        evidence_competing_domain_flag = character(),
        passes_specificity_conflict_filters = logical()
    )
}

#' Scan Anchor-Triggered Ultra-Short-ORF RiPP Precursor Motifs
#'
#' Automatically inspects assemblies carrying strong (\code{E < 1e-10})
#' cytochrome P450 (\code{PGAP_CYP450_TxtE}, \code{PGAP_P450_cycloAA_1}) or
#' \code{ThiF} biosynthetic anchors for RBS-supported ultra-short ORFs
#' (biarylitide pentapeptide \code{M[R/K/S/T]Y[L/F/Y]H}, microcin C7
#' \code{MRX4N} heptapeptide, and ThiF-associated \code{EEN} microcin).
#'
#' @param loaded_inputs List returned by \code{\link{load_genome_inputs}}.
#' @param hmm_manifest List returned by \code{\link{load_default_hmm_manifest}}.
#' @param strict_all_three_nulls_only Logical; when \code{TRUE}, omits
#'     single-observation monitor calls
#'     (\code{statistical_validation_status ==
#'     "preliminary_single_observation_monitor"}).
#'
#' @return A \code{\link[tibble]{tibble}} of validated short-ORF motif hits.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' loaded_inputs <- load_genome_inputs(sample_sheet)
#' scan_anchor_triggered_short_orfs(loaded_inputs, load_default_hmm_manifest())
#' @export
scan_anchor_triggered_short_orfs <- function(
    loaded_inputs,
    hmm_manifest = load_default_hmm_manifest(),
    strict_all_three_nulls_only = FALSE
) {
    domtbl <- loaded_inputs[["domtbl"]]
    if (nrow(domtbl) == 0L) {
        return(empty_short_orf_calls_table())
    }

    strong_hits <- domtbl[domtbl[["evalue_full"]] < 1e-10, , drop = FALSE]
    if (nrow(strong_hits) == 0L) {
        return(empty_short_orf_calls_table())
    }

    p450_rx <- hmm_manifest[["cytochrome_p450_short_orf_anchor_regex"]]
    thif_models <- hmm_manifest[["thif_short_orf_anchor_models"]]

    p450_mask <- stringr::str_detect(strong_hits[["query_name"]], p450_rx)
    thif_mask <- strong_hits[["query_name"]] %in% thif_models
    p450_anchors <- dplyr::distinct(
        strong_hits[p450_mask, c("genome_id", "target_name"), drop = FALSE]
    )
    thif_anchors <- dplyr::distinct(
        strong_hits[thif_mask, c("genome_id", "target_name"), drop = FALSE]
    )

    scanners <- short_orf_scanner_definitions()
    collected_hits <- list()

    for (scanner_spec in scanners) {
        anchor_tbl <- if (
            scanner_spec[["anchor_group"]] == "cytochrome_p450"
        ) {
            p450_anchors
        } else {
            thif_anchors
        }
        if (nrow(anchor_tbl) == 0L) {
            next
        }

        target_genomes <- unique(anchor_tbl[["genome_id"]])
        for (current_genome_id in target_genomes) {
            genome_entry <- loaded_inputs[["per_genome"]][[current_genome_id]]
            if (is.null(genome_entry)) {
                next
            }
            anchor_pids <- anchor_tbl[["target_name"]][
                anchor_tbl[["genome_id"]] == current_genome_id
            ]
            genome_hits <- scan_single_anchor_short_orf_hits(
                genome_entry = genome_entry,
                anchor_prot_ids = anchor_pids,
                scanner_spec = scanner_spec
            )
            if (!is.null(genome_hits) && nrow(genome_hits) > 0L) {
                collected_hits[[length(collected_hits) + 1L]] <- genome_hits
            }
        }
    }

    if (length(collected_hits) == 0L) {
        return(empty_short_orf_calls_table())
    }

    combined <- dplyr::bind_rows(collected_hits)
    coord_key <- paste(
        combined[["genome_id"]], combined[["seqnames"]],
        combined[["start"]], combined[["end"]],
        combined[["strand"]], combined[["evidence_cleavage_motif"]],
        sep = "::"
    )
    combined <- combined[!duplicated(coord_key), , drop = FALSE]
    if (strict_all_three_nulls_only) {
        combined <- combined[
            combined[["statistical_validation_status"]] ==
                "validated_all_three_nulls",
            ,
            drop = FALSE
        ]
    }
    if (nrow(combined) == 0L) {
        return(empty_short_orf_calls_table())
    }

    hash_inputs <- paste(
        combined[["genome_id"]],
        combined[["seqnames"]],
        combined[["strand"]],
        combined[["start"]],
        combined[["end"]],
        combined[["amino_acid_seq"]],
        sep = "|"
    )
    combined[["candidate_sha256_id"]] <- as.character(
        openssl::sha256(hash_inputs)
    )
    combined[, colnames(empty_short_orf_calls_table()), drop = FALSE]
}
