classify_precursor_hmm_superfamily <- function(hmm_names) {
    labels <- dplyr::case_when(
        stringr::str_detect(
            hmm_names, "(?i)quorum_AgrD|AgrD|^ComX$"
        ) ~ "aip_quorum",
        stringr::str_detect(
            hmm_names,
            paste0(
                "(?i)Lantibiotic|plantaricin|L_biotic|Mersacidin|lant_|",
                "Lant_leader|LD_lanti|Gallidermin|Bacteriocin_IIc|LcnG|",
                "DUF5976|DUF2232|SapB_AmfS|^RamS$|lanthi_"
            )
        ) ~ "lanthipeptide",
        stringr::str_detect(
            hmm_names, "(?i)circ_ocin|TIGR03651|Bacteriocin_IId|aureocin|CclA"
        ) ~ "circular_or_leaderless_bacteriocin",
        stringr::str_detect(
            hmm_names,
            paste0(
                "(?i)lasso|DUF5972|PadeA|burhizin|benenodin|",
                "albusnod|lario|rhodolasso|J25"
            )
        ) ~ "lassopeptide",
        stringr::str_detect(
            hmm_names, "(?i)sacti|aroma_sacti|StsA|Sublancin|thiovirid"
        ) ~ "sactipeptide",
        stringr::str_detect(
            hmm_names, "(?i)Moor_cyan|pren_cyc|het_cyc"
        ) ~ "cyanobactin",
        stringr::str_detect(hmm_names, "(?i)thiopep|Thiopep") ~ "thiopeptide",
        stringr::str_detect(
            hmm_names, "(?i)microcin|E492|MccV|MchB|Enterotoxin"
        ) ~ "linear_microcin",
        stringr::str_detect(hmm_names, "(?i)glycocin|SunS") ~ "glycocin",
        stringr::str_detect(
            hmm_names, "(?i)microvirid"
        ) ~ "microviridin_graspetide",
        stringr::str_detect(
            hmm_names,
            paste0(
                "(?i)rSAM_RiPP_|streptamidine|cittilin|TfxA|daptide|",
                "linaridin|tryptorubin"
            )
        ) ~ "other_ripp_precursor",
        TRUE ~ NA_character_
    )
    unique(stats::na.omit(labels))
}

build_superfamily_lookup_map <- function(domtbl_table, hmm_manifest) {
    sig_domtbl <- domtbl_table[
        domtbl_table[["evalue_full"]] < 1e-5,
        ,
        drop = FALSE
    ]
    observed_roles <- classify_hmm_profile_roles(sig_domtbl[["query_name"]])
    prec_models <- unique(c(
        hmm_manifest[["all_curated_precursor_models"]],
        observed_roles[["precursor_domains"]]
    ))
    prec_hits <- sig_domtbl[
        sig_domtbl[["query_name"]] %in% prec_models,
        ,
        drop = FALSE
    ]
    if (nrow(prec_hits) == 0L) {
        return(list())
    }
    by_uuid <- split(prec_hits[["query_name"]], prec_hits[["protein_uuid"]])
    lapply(by_uuid, classify_precursor_hmm_superfamily)
}

check_opp_strand_superfamily_compat <- function(
    precursor_uuids,
    superfamily_map
) {
    if (length(precursor_uuids) < 2L) {
        return(FALSE)
    }
    pair_mat <- utils::combn(seq_along(precursor_uuids), 2L)
    for (col_idx in seq_len(ncol(pair_mat))) {
        uuid_left <- precursor_uuids[pair_mat[1L, col_idx]]
        uuid_right <- precursor_uuids[pair_mat[2L, col_idx]]
        fam_left <- superfamily_map[[uuid_left]]
        fam_right <- superfamily_map[[uuid_right]]
        if (is.null(fam_left)) fam_left <- character()
        if (is.null(fam_right)) fam_right <- character()
        if (length(intersect(fam_left, fam_right)) > 0L) {
            return(TRUE)
        }
    }
    FALSE
}

calculate_region_sequence_identities <- function(aa_sequences) {
    valid_seqs <- aa_sequences[!is.na(aa_sequences) & nzchar(aa_sequences)]
    if (length(valid_seqs) < 2L) {
        return(list(full_id = 0, leader_id = 0))
    }
    pair_mat <- utils::combn(seq_along(valid_seqs), 2L)
    left_seqs <- valid_seqs[pair_mat[1L, ]]
    right_seqs <- valid_seqs[pair_mat[2L, ]]
    full_align <- pwalign::pairwiseAlignment(
        Biostrings::AAStringSet(left_seqs),
        Biostrings::AAStringSet(right_seqs),
        type = "global"
    )
    full_scores <- pwalign::nmatch(full_align) /
        pmax(nchar(left_seqs), nchar(right_seqs))

    left_lead <- substr(left_seqs, 1L, pmin(25L, nchar(left_seqs)))
    right_lead <- substr(right_seqs, 1L, pmin(25L, nchar(right_seqs)))
    lead_align <- pwalign::pairwiseAlignment(
        Biostrings::AAStringSet(left_lead),
        Biostrings::AAStringSet(right_lead),
        type = "global"
    )
    lead_scores <- pwalign::nmatch(lead_align) /
        pmax(nchar(left_lead), nchar(right_lead))
    list(full_id = max(full_scores), leader_id = max(lead_scores))
}

build_region_pair_evidence <- function(
    region_candidates,
    max_orfs_per_region = 25L,
    anchor_radius_bp = 5000L,
    split_anchor_gap_bp = 500L
) {
    comp_pts <- tidyr::replace_na(region_candidates[["composition_score"]], 0L)
    arch_pts <- tidyr::replace_na(region_candidates[["architecture_score"]], 0L)
    prec_pts <- 3L * as.integer(
        region_candidates[["evidence_precursor_hmm"]] %in% TRUE
    )
    prio_pts <- comp_pts + arch_pts + prec_pts
    region_candidates <- region_candidates[
        order(-prio_pts),
        ,
        drop = FALSE
    ]
    region_candidates <- utils::head(region_candidates, max_orfs_per_region)

    orf_count <- nrow(region_candidates)
    if (orf_count < 2L) {
        return(tibble::tibble())
    }

    pair_mat <- utils::combn(seq_len(orf_count), 2L)
    idx_first <- pair_mat[1L, ]
    idx_second <- pair_mat[2L, ]

    seq_first <- as.character(region_candidates[["amino_acid_seq"]][idx_first])
    seq_second <- as.character(
        region_candidates[["amino_acid_seq"]][idx_second]
    )
    both_valid <- !is.na(seq_first) & !is.na(seq_second) &
        nzchar(seq_first) & nzchar(seq_second)
    full_id_vec <- rep(NA_real_, length(idx_first))
    lead_id_vec <- rep(NA_real_, length(idx_first))

    if (any(both_valid)) {
        left_valid <- seq_first[both_valid]
        right_valid <- seq_second[both_valid]
        full_al <- pwalign::pairwiseAlignment(
            Biostrings::AAStringSet(left_valid),
            Biostrings::AAStringSet(right_valid),
            type = "global"
        )
        full_id_vec[both_valid] <- pwalign::nmatch(full_al) /
            pmax(nchar(left_valid), nchar(right_valid))

        left_lead <- substr(left_valid, 1L, pmin(25L, nchar(left_valid)))
        right_lead <- substr(right_valid, 1L, pmin(25L, nchar(right_valid)))
        lead_al <- pwalign::pairwiseAlignment(
            Biostrings::AAStringSet(left_lead),
            Biostrings::AAStringSet(right_lead),
            type = "global"
        )
        lead_id_vec[both_valid] <- pwalign::nmatch(lead_al) /
            pmax(nchar(left_lead), nchar(right_lead))
    }

    s1 <- region_candidates[["start"]][idx_first]
    e1 <- region_candidates[["end"]][idx_first]
    s2 <- region_candidates[["start"]][idx_second]
    e2 <- region_candidates[["end"]][idx_second]
    c1 <- as.character(region_candidates[["seqnames"]][idx_first])
    c2 <- as.character(region_candidates[["seqnames"]][idx_second])
    str1 <- as.character(region_candidates[["strand"]][idx_first])
    str2 <- as.character(region_candidates[["strand"]][idx_second])
    a1 <- region_candidates[["nearest_anchor_id"]][idx_first]
    a2 <- region_candidates[["nearest_anchor_id"]][idx_second]
    d1 <- region_candidates[["distance_to_anchor_bp"]][idx_first]
    d2 <- region_candidates[["distance_to_anchor_bp"]][idx_second]

    pair_overlap <- pmin(e1, e2) - pmax(s1, s2) + 1L
    pair_gap <- pmax(s1, s2) - pmin(e1, e2) - 1L
    same_contig <- (c1 == c2)
    pair_span <- ifelse(
        same_contig,
        pmax(e1, e2) - pmin(s1, s2) + 1L,
        Inf
    )
    same_strand <- (str1 == str2)
    both_anchors <- !is.na(a1) & !is.na(a2)
    same_anchor <- both_anchors & (a1 == a2)
    diff_anchor <- both_anchors & (a1 != a2)

    arch1 <- tidyr::replace_na(
        region_candidates[["composition_score"]][idx_first], 0L
    ) +
        tidyr::replace_na(
            region_candidates[["architecture_score"]][idx_first], 0L
        )
    arch2 <- tidyr::replace_na(
        region_candidates[["composition_score"]][idx_second], 0L
    ) +
        tidyr::replace_na(
            region_candidates[["architecture_score"]][idx_second], 0L
        )
    p_hmm1 <- region_candidates[["evidence_precursor_hmm"]][idx_first] %in% TRUE
    p_hmm2 <- region_candidates[["evidence_precursor_hmm"]][
        idx_second
    ] %in% TRUE

    tibble::tibble(
        pair_uuid1 = region_candidates[["candidate_uuid"]][idx_first],
        pair_uuid2 = region_candidates[["candidate_uuid"]][idx_second],
        pair_full_id = full_id_vec,
        pair_leader_id = lead_id_vec,
        pair_same_anchor_2k = (same_contig & same_anchor &
            (pair_overlap <= 15L) & (d1 <= 2000L) & (d2 <= 2000L)) %in% TRUE,
        pair_same_anchor_5k = (same_contig & same_anchor &
            (pair_overlap <= 15L) &
            (d1 <= anchor_radius_bp) & (d2 <= anchor_radius_bp)) %in% TRUE,
        pair_split_anchors_2k = (same_contig & diff_anchor &
            (pair_overlap <= 15L) & (pair_gap <= split_anchor_gap_bp) &
            (d1 <= 2000L) & (d2 <= 2000L)) %in% TRUE,
        pair_gap_bp = pair_gap,
        pair_span_bp = pair_span,
        pair_tight_same_strand = (same_contig & same_strand &
            (pair_overlap <= 15L) & (pair_gap <= 60L)) %in% TRUE,
        pair_same_strand = same_strand %in% TRUE,
        pair_same_contig = same_contig %in% TRUE,
        pair_same_anchor = same_anchor %in% TRUE,
        pair_min_arch = pmin(arch1, arch2),
        pair_both_prec_hmm = p_hmm1 & p_hmm2
    )
}

evaluate_single_locus_coordination <- function(
    locus_core_orfs,
    superfamily_map,
    region_fallback_max_span_bp = 5000L,
    require_opp_strand_hmm_compat = TRUE
) {
    leader_sim_min <- 0.36
    coord_score_min <- 5L
    anchor_radius_bp <- 5000L
    split_anchor_gap_bp <- 500L

    arch_labels <- c(
        single_precursor = "1. Single_Precursor_Candidate",
        duplicated_pair = "2. Paralogous_Duplicated_Pair (>=50% ID)",
        divergent_pair = "3. Divergent_Shared_Anchor_Pair (<50% ID)",
        homologous_array = "4. Homologous_Multi_Copy_Array (>=3 copies)",
        uncoordinated_multi = "5. Uncoordinated_Multi_ORF_Neighborhood"
    )

    eff_prec_hmm <- locus_core_orfs[[
        "evidence_precursor_hmm_corroborated"
    ]] %in% TRUE
    stop_keys <- paste(
        locus_core_orfs[["seqnames"]],
        locus_core_orfs[["strand"]],
        ifelse(
            locus_core_orfs[["strand"]] == "+",
            locus_core_orfs[["end"]],
            locus_core_orfs[["start"]]
        ),
        sep = ":"
    )
    orf_widths <- locus_core_orfs[["end"]] - locus_core_orfs[["start"]] + 1L
    canon_order <- order(-orf_widths)
    canonical_orfs <- locus_core_orfs[canon_order, , drop = FALSE]
    eff_prec_hmm <- eff_prec_hmm[canon_order]
    keep_unique <- !duplicated(stop_keys[canon_order])
    canonical_orfs <- canonical_orfs[keep_unique, , drop = FALSE]
    eff_prec_hmm <- eff_prec_hmm[keep_unique]

    count_orfs <- nrow(canonical_orfs)
    if (count_orfs == 0L) {
        return(list(
            qualifying_core_orf_count = 0L,
            coordination_score = 0L,
            machinery_points = 0L,
            similarity_points = 0L,
            compactness_points = 0L,
            precursor_hmm_points = 0L,
            is_coordinated_multi_precursor = FALSE,
            coordination_evidence_basis = "uncoordinated",
            predicted_operon_architecture = arch_labels[["single_precursor"]]
        ))
    }

    dist_vec <- canonical_orfs[["distance_to_anchor_bp"]]
    anc_vec <- canonical_orfs[["nearest_anchor_id"]]
    labels_5kb <- stats::na.omit(anc_vec[dist_vec <= anchor_radius_bp])
    count_same_5k <- if (length(labels_5kb) > 0L) {
        as.integer(max(table(labels_5kb)))
    } else {
        0L
    }
    labels_2kb <- stats::na.omit(anc_vec[dist_vec <= 2000L])
    count_same_2k <- if (length(labels_2kb) > 0L) {
        as.integer(max(table(labels_2kb)))
    } else {
        0L
    }
    max_tandem <- max(
        tidyr::replace_na(canonical_orfs[["tandem_array_size"]], 1L)
    )
    count_prec_hmm <- sum(eff_prec_hmm)
    opp_compat <- check_opp_strand_superfamily_compat(
        canonical_orfs[["candidate_uuid"]][eff_prec_hmm],
        superfamily_map = superfamily_map
    )

    contig_spans <- vapply(
        split(
            seq_len(count_orfs),
            as.character(canonical_orfs[["seqnames"]])
        ),
        function(idx_vec) {
            max(canonical_orfs[["end"]][idx_vec]) -
                min(canonical_orfs[["start"]][idx_vec]) + 1
        },
        numeric(1L)
    )
    sum_spans_bp <- sum(contig_spans)

    pair_tbl <- if (count_orfs >= 2L) {
        build_region_pair_evidence(
            canonical_orfs,
            anchor_radius_bp = anchor_radius_bp,
            split_anchor_gap_bp = split_anchor_gap_bp
        )
    } else {
        tibble::tibble()
    }

    reg_sim <- calculate_region_sequence_identities(
        canonical_orfs[["amino_acid_seq"]]
    )
    region_max_full <- reg_sim[["full_id"]]

    has_split_2k <- FALSE
    has_tight_operon <- FALSE
    any_same_strand <- FALSE
    span_capped_full <- 0
    count_sim_pairs <- 0L
    pair_best_full <- NA_real_
    pair_best_lead <- NA_real_

    if (nrow(pair_tbl) > 0L) {
        has_split_2k <- any(
            pair_tbl[["pair_split_anchors_2k"]] &
                (pair_tbl[["pair_min_arch"]] >= 1L),
            na.rm = TRUE
        )
        has_tight_operon <- any(
            pair_tbl[["pair_tight_same_strand"]] &
                pair_tbl[["pair_same_anchor_5k"]] &
                (pair_tbl[["pair_min_arch"]] >= 1L) &
                ((!is.na(pair_tbl[["pair_full_id"]]) &
                    (pair_tbl[["pair_full_id"]] >= 0.26)) |
                    (!is.na(pair_tbl[["pair_leader_id"]]) &
                        (pair_tbl[["pair_leader_id"]] >= 0.30))),
            na.rm = TRUE
        )
        any_same_strand <- any(pair_tbl[["pair_same_strand"]], na.rm = TRUE)
        valid_span <- pair_tbl[["pair_same_contig"]] &
            (pair_tbl[["pair_span_bp"]] <= region_fallback_max_span_bp) &
            !is.na(pair_tbl[["pair_full_id"]])
        if (any(valid_span)) {
            span_capped_full <- max(pair_tbl[["pair_full_id"]][valid_span])
        }

        pair_5k <- pair_tbl[pair_tbl[["pair_same_anchor_5k"]], , drop = FALSE]
        if (nrow(pair_5k) > 0L) {
            pair_sim_ok <- (!is.na(pair_5k[["pair_full_id"]]) &
                (pair_5k[["pair_full_id"]] >= 0.30)) |
                (!is.na(pair_5k[["pair_leader_id"]]) &
                    (pair_5k[["pair_leader_id"]] >= leader_sim_min))
            pair_qual <- pair_5k[["pair_same_anchor_2k"]] |
                (pair_5k[["pair_same_anchor_5k"]] &
                    (pair_sim_ok | pair_5k[["pair_both_prec_hmm"]]))
            if (any(pair_qual)) {
                qual_sub <- pair_5k[pair_qual, , drop = FALSE]
                count_sim_pairs <- sum(pair_sim_ok[pair_qual], na.rm = TRUE)
                if (any(!is.na(qual_sub[["pair_full_id"]]))) {
                    pair_best_full <- max(
                        qual_sub[["pair_full_id"]], na.rm = TRUE
                    )
                }
                if (any(!is.na(qual_sub[["pair_leader_id"]]))) {
                    pair_best_lead <- max(
                        qual_sub[["pair_leader_id"]], na.rm = TRUE
                    )
                }
            }
        }
    }

    eff_fallback_full <- if (is.infinite(region_fallback_max_span_bp)) {
        region_max_full
    } else {
        span_capped_full
    }
    full_evidence <- dplyr::coalesce(pair_best_full, eff_fallback_full)
    leader_evidence <- pair_best_lead

    machinery_points <- if (count_same_2k >= 2L) {
        3L
    } else if (count_same_5k >= 2L) {
        2L
    } else if (has_split_2k) {
        2L
    } else {
        0L
    }

    similarity_points <- if (
        max_tandem >= 3L || (!is.na(full_evidence) && full_evidence >= 0.50)
    ) {
        3L
    } else if (
        max_tandem == 2L ||
            (!is.na(full_evidence) && full_evidence >= 0.30) ||
            (!is.na(leader_evidence) && leader_evidence >= leader_sim_min)
    ) {
        2L
    } else if (has_tight_operon) {
        2L
    } else {
        0L
    }

    compactness_points <- if (count_orfs >= 2L && sum_spans_bp <= 15000L) {
        1L
    } else {
        0L
    }

    precursor_hmm_points <- if (
        count_prec_hmm >= 2L &&
            (!require_opp_strand_hmm_compat ||
                similarity_points > 0L ||
                any_same_strand ||
                opp_compat)
    ) {
        3L
    } else if (count_prec_hmm >= 1L && count_orfs >= 2L) {
        1L
    } else {
        0L
    }

    coord_score <- machinery_points + similarity_points +
        compactness_points + precursor_hmm_points
    is_coord_multi <- (count_orfs >= 2L) &
        (coord_score >= coord_score_min) &
        ((similarity_points > 0L) | (precursor_hmm_points >= 2L))

    coord_basis <- if (!is_coord_multi) {
        "uncoordinated"
    } else if (max_tandem >= 3L && count_orfs >= 3L) {
        "homologous_array_graph"
    } else if (count_sim_pairs >= 1L) {
        "qualifying_2kb_pair_similarity"
    } else if (max_tandem == 2L) {
        "tandem_pair_graph"
    } else if (has_tight_operon) {
        "tight_bicistronic_operon_pair"
    } else if (has_split_2k) {
        "co_clustered_split_maturase_pair"
    } else if (
        !is.na(eff_fallback_full) &&
            eff_fallback_full >= 0.30 &&
            similarity_points >= 2L
    ) {
        "region_wide_sequence_duplication"
    } else if (precursor_hmm_points >= 3L && machinery_points >= 2L) {
        "shared_machinery_plus_dual_precursor_hmms"
    } else {
        "mixed_evidence"
    }

    pred_arch <- if (count_orfs <= 1L) {
        arch_labels[["single_precursor"]]
    } else if (!is_coord_multi) {
        arch_labels[["uncoordinated_multi"]]
    } else if (max_tandem >= 3L && count_orfs >= 3L) {
        arch_labels[["homologous_array"]]
    } else if (!is.na(full_evidence) && full_evidence >= 0.50) {
        arch_labels[["duplicated_pair"]]
    } else if (count_orfs >= 3L && region_max_full >= 0.40) {
        arch_labels[["homologous_array"]]
    } else {
        arch_labels[["divergent_pair"]]
    }

    list(
        qualifying_core_orf_count = as.integer(count_orfs),
        coordination_score = as.integer(coord_score),
        machinery_points = as.integer(machinery_points),
        similarity_points = as.integer(similarity_points),
        compactness_points = as.integer(compactness_points),
        precursor_hmm_points = as.integer(precursor_hmm_points),
        is_coordinated_multi_precursor = isTRUE(is_coord_multi),
        coordination_evidence_basis = coord_basis,
        predicted_operon_architecture = pred_arch
    )
}

#' Call Coordinated Multi-Precursor RiPP Operons Across 20-kb Regions
#'
#' Consolidates high-confidence precursor calls into non-overlapping 20-kb
#' genomic loci per assembly contig and evaluates four-pillar multi-precursor
#' coordination (shared biosynthetic machinery, pairwise full/leader sequence
#' similarity, cluster compactness, and corroborated precursor HMM support)
#' with the 5-kb region-fallback span cap and opposite-strand superfamily
#' compatibility guard.
#'
#' @param high_confidence_table Tibble of high-confidence precursor calls
#'     combining core and short-ORF motif predictions.
#' @param loaded_inputs List returned by \code{\link{load_genome_inputs}}.
#' @param hmm_manifest List returned by \code{\link{load_default_hmm_manifest}}.
#' @param region_merge_gap_bp Integer maximum gap in base pairs for merging
#'     nearby high-confidence calls into a single locus (default \code{20000L}).
#' @param region_fallback_max_span_bp Numeric maximum inter-ORF genomic span in
#'     base pairs allowed for region-wide similarity fallback
#'     (default \code{5000L}).
#' @param require_opp_strand_hmm_compat Logical; require shared precursor HMM
#'     superfamily compatibility when opposite-strand ORFs share zero sequence
#'     identity (default \code{TRUE}).
#'
#' @return A \code{\link[GenomicRanges]{GRanges}} object describing every
#'     merged 20-kb RiPP locus and its coordination classification.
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
call_multi_precursors <- function(
    high_confidence_table,
    loaded_inputs,
    hmm_manifest = load_default_hmm_manifest(),
    region_merge_gap_bp = 20000L,
    region_fallback_max_span_bp = 5000L,
    require_opp_strand_hmm_compat = TRUE
) {
    if (nrow(high_confidence_table) == 0L) {
        return(GenomicRanges::GRanges())
    }

    superfamily_map <- build_superfamily_lookup_map(
        domtbl_table = loaded_inputs[["domtbl"]],
        hmm_manifest = hmm_manifest
    )

    merge_keys <- paste(
        high_confidence_table[["genome_id"]],
        high_confidence_table[["seqnames"]],
        sep = "::"
    )
    raw_ranges <- GenomicRanges::GRanges(
        seqnames = merge_keys,
        ranges = IRanges::IRanges(
            start = high_confidence_table[["start"]],
            end = high_confidence_table[["end"]]
        )
    )
    reduced_loci <- GenomicRanges::reduce(
        raw_ranges,
        min.gapwidth = region_merge_gap_bp,
        with.revmap = TRUE
    )
    rev_map <- S4Vectors::mcols(reduced_loci)[["revmap"]]

    locus_count <- length(reduced_loci)
    locus_ids <- paste0("ripp_locus_", seq_len(locus_count))
    locus_genomes <- character(locus_count)
    locus_contigs <- character(locus_count)
    hc_orf_counts <- integer(locus_count)
    qual_core_counts <- integer(locus_count)
    coord_scores <- integer(locus_count)
    mach_pts <- integer(locus_count)
    sim_pts <- integer(locus_count)
    comp_pts <- integer(locus_count)
    hmm_pts <- integer(locus_count)
    coord_flags <- logical(locus_count)
    coord_bases <- character(locus_count)
    arch_preds <- character(locus_count)
    member_uuids <- character(locus_count)

    for (locus_idx in seq_len(locus_count)) {
        row_idx <- rev_map[[locus_idx]]
        sub_tbl <- high_confidence_table[row_idx, , drop = FALSE]
        locus_genomes[locus_idx] <- sub_tbl[["genome_id"]][1L]
        locus_contigs[locus_idx] <- as.character(sub_tbl[["seqnames"]][1L])
        hc_orf_counts[locus_idx] <- nrow(sub_tbl)
        member_uuids[locus_idx] <- paste(
            sub_tbl[["candidate_uuid"]], collapse = ";"
        )

        qual_mask <- (sub_tbl[["confidence_category"]] ==
            "high_confidence_core") &
            ((sub_tbl[["prediction_source"]] == "prodigal") |
                ((sub_tbl[["prediction_source"]] == "six_frame_rescue") &
                    (sub_tbl[["evidence_tandem_array_route"]] %in% TRUE)))
        qual_sub <- sub_tbl[qual_mask, , drop = FALSE]

        coord_eval <- evaluate_single_locus_coordination(
            locus_core_orfs = qual_sub,
            superfamily_map = superfamily_map,
            region_fallback_max_span_bp = region_fallback_max_span_bp,
            require_opp_strand_hmm_compat = require_opp_strand_hmm_compat
        )

        qual_core_counts[locus_idx] <- coord_eval[["qualifying_core_orf_count"]]
        coord_scores[locus_idx] <- coord_eval[["coordination_score"]]
        mach_pts[locus_idx] <- coord_eval[["machinery_points"]]
        sim_pts[locus_idx] <- coord_eval[["similarity_points"]]
        comp_pts[locus_idx] <- coord_eval[["compactness_points"]]
        hmm_pts[locus_idx] <- coord_eval[["precursor_hmm_points"]]
        coord_flags[locus_idx] <- coord_eval[["is_coordinated_multi_precursor"]]
        coord_bases[locus_idx] <- coord_eval[["coordination_evidence_basis"]]
        arch_preds[locus_idx] <- coord_eval[["predicted_operon_architecture"]]
    }

    GenomicRanges::GRanges(
        seqnames = locus_contigs,
        ranges = IRanges::IRanges(
            start = BiocGenerics::start(reduced_loci),
            end = BiocGenerics::end(reduced_loci)
        ),
        strand = "*",
        genome_id = locus_genomes,
        locus_id = locus_ids,
        high_confidence_orf_count = hc_orf_counts,
        qualifying_core_orf_count = qual_core_counts,
        coordination_score = coord_scores,
        machinery_points = mach_pts,
        similarity_points = sim_pts,
        compactness_points = comp_pts,
        precursor_hmm_points = hmm_pts,
        is_coordinated_multi_precursor = coord_flags,
        coordination_evidence_basis = coord_bases,
        predicted_operon_architecture = arch_preds,
        member_candidate_uuids = member_uuids
    )
}
