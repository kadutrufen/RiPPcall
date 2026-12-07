combine_granges_list <- function(granges_list) {
    non_empty_list <- Filter(
        function(item_ranges) length(item_ranges) > 0L,
        granges_list
    )
    if (length(non_empty_list) == 0L) {
        return(GenomicRanges::GRanges())
    }
    if (length(non_empty_list) == 1L) {
        return(non_empty_list[[1L]])
    }
    unified_seqlevels <- unique(unlist(
        lapply(non_empty_list, GenomeInfoDb::seqlevels),
        use.names = FALSE
    ))
    aligned_list <- lapply(non_empty_list, function(item_ranges) {
        GenomeInfoDb::seqlevels(item_ranges) <- unified_seqlevels
        item_ranges
    })
    do.call(c, unname(aligned_list))
}

rbs_spacer_weight_map <- function() {
    stats::setNames(
        c(
            0.50, 0.75, 1.00, 1.00, 1.00, 0.95, 0.85,
            0.70, 0.55, 0.40, 0.25, 0.15, 0.10
        ),
        as.character(3:15)
    )
}

#' Score Upstream Shine-Dalgarno Ribosome Binding Site Windows
#'
#' Scores 12-nucleotide upstream DNA windows (positions -15 to -4 relative to
#' the start codon) against canonical bacterial Shine-Dalgarno purine motifs
#' with optimal spacer distance weighting.
#'
#' @param upstream_sequences Character vector of 12-nt uppercase upstream DNA
#'     windows (5' to 3' on the coding strand).
#'
#' @return A \code{\link[tibble]{tibble}} with columns \code{upstream_seq},
#'     \code{rbs_motif_class}, \code{rbs_spacer}, \code{rbs_purine_fraction},
#'     and \code{rbs_score}.
#' @examples
#' score_shine_dalgarno_rbs(c("AAGGAGGTGATC", "TTTTTTTTTTTT"))
#' @export
score_shine_dalgarno_rbs <- function(upstream_sequences) {
    count_windows <- length(upstream_sequences)
    if (count_windows == 0L) {
        return(tibble::tibble(
            upstream_seq = character(),
            rbs_motif_class = character(),
            rbs_spacer = integer(),
            rbs_purine_fraction = numeric(),
            rbs_score = numeric()
        ))
    }

    rbs_downstream_bp <- 4L
    motif_catalog <- c(
        "AGGAGG", "GGAGGA", "GAGGAG", "AGGAGA",
        "AGGAG", "GGAGG", "GAGG", "AGGA", "GGAG"
    )
    spacer_weights <- rbs_spacer_weight_map()

    purine_fraction <- stringr::str_count(upstream_sequences, "[AG]") /
        pmax(1L, nchar(upstream_sequences))
    best_motif_score <- rep(0, count_windows)
    motif_class <- rep(NA_character_, count_windows)
    best_spacer_nt <- rep(NA_integer_, count_windows)
    window_nt_length <- nchar(upstream_sequences[1L])

    for (motif_string in motif_catalog) {
        motif_nt_length <- nchar(motif_string)
        if (motif_nt_length > window_nt_length) {
            next
        }
        motif_chars <- strsplit(motif_string, "")[[1L]]
        max_mismatches <- if (motif_nt_length >= 5L) 1L else 0L
        num_starts <- window_nt_length - motif_nt_length + 1L

        for (win_pos in seq_len(num_starts)) {
            motif_end <- win_pos + motif_nt_length - 1L
            spacer_nt <- window_nt_length - motif_end + rbs_downstream_bp - 1L
            spacer_weight <- unname(spacer_weights[as.character(spacer_nt)])
            if (is.na(spacer_weight)) {
                next
            }

            mismatch_counts <- rep(0L, count_windows)
            for (char_idx in seq_len(motif_nt_length)) {
                pos_idx <- win_pos + char_idx - 1L
                observed_base <- substr(upstream_sequences, pos_idx, pos_idx)
                mismatch_counts <- mismatch_counts +
                    (observed_base != motif_chars[char_idx])
            }

            raw_score <- ifelse(
                mismatch_counts == 0L,
                spacer_weight,
                ifelse(
                    mismatch_counts <= max_mismatches,
                    0.65 * spacer_weight,
                    0
                )
            )
            improves_best <- (mismatch_counts <= max_mismatches) &
                (raw_score > best_motif_score)
            if (any(improves_best)) {
                best_motif_score[improves_best] <- raw_score[improves_best]
                motif_class[improves_best] <- ifelse(
                    mismatch_counts[improves_best] == 0L,
                    "exact",
                    "1-mismatch"
                )
                best_spacer_nt[improves_best] <- spacer_nt
            }
        }
    }

    final_rbs_score <- ifelse(
        best_motif_score > 0,
        pmin(1, 0.70 * best_motif_score + 0.30 * purine_fraction),
        pmin(1, 0.25 * purine_fraction)
    )
    motif_class <- ifelse(best_motif_score > 0, motif_class, "none")

    tibble::tibble(
        upstream_seq = upstream_sequences,
        rbs_motif_class = motif_class,
        rbs_spacer = best_spacer_nt,
        rbs_purine_fraction = purine_fraction,
        rbs_score = final_rbs_score
    )
}

find_in_frame_codon_starts <- function(frame_dna_seq, codon_motifs) {
    hit_positions <- integer()
    for (codon_string in codon_motifs) {
        codon_matches <- BiocGenerics::start(
            Biostrings::matchPattern(codon_string, frame_dna_seq, fixed = TRUE)
        )
        in_frame_hits <- codon_matches[(codon_matches - 1L) %% 3L == 0L]
        hit_positions <- c(hit_positions, in_frame_hits)
    }
    sort(unique(hit_positions))
}

scan_oriented_six_frame_window <- function(
    window_dna_seq,
    strand_sign,
    window_start_bp,
    window_end_bp,
    contig_name,
    prodigal_coord_keys,
    min_aa = 20L,
    max_aa = 110L,
    translate_batch_size = 10000L
) {
    window_length_bp <- length(window_dna_seq)
    if (window_length_bp < 3L * (min_aa + 1L)) {
        return(NULL)
    }

    start_motifs <- c("ATG", "GTG", "TTG")
    stop_motifs <- c("TAA", "TAG", "TGA")
    frame_results <- vector("list", 3L)

    for (frame_offset in 0:2) {
        trimmed_end <- window_length_bp -
            ((window_length_bp - frame_offset) %% 3L)
        if (trimmed_end < frame_offset + 3L) {
            next
        }
        frame_dna <- Biostrings::subseq(
            window_dna_seq,
            start = frame_offset + 1L,
            end = trimmed_end
        )

        start_nt <- find_in_frame_codon_starts(frame_dna, start_motifs)
        stop_nt <- find_in_frame_codon_starts(frame_dna, stop_motifs)
        if (!length(start_nt) || !length(stop_nt)) {
            next
        }

        start_codons <- (start_nt - 1L) %/% 3L + 1L
        stop_codons <- (stop_nt - 1L) %/% 3L + 1L
        next_stop_idx <- findInterval(start_codons, stop_codons) + 1L
        has_stop <- next_stop_idx <= length(stop_codons)
        if (!any(has_stop)) {
            next
        }

        valid_starts <- start_codons[has_stop]
        valid_stops <- stop_codons[next_stop_idx[has_stop]]
        peptide_lengths <- valid_stops - valid_starts
        keep_length <- peptide_lengths >= min_aa & peptide_lengths <= max_aa
        if (!any(keep_length)) {
            next
        }

        valid_starts <- valid_starts[keep_length]
        valid_stops <- valid_stops[keep_length]
        peptide_lengths <- peptide_lengths[keep_length]

        local_start_bp <- frame_offset + 1L + 3L * (valid_starts - 1L)
        local_end_bp <- frame_offset + 3L * valid_stops

        if (strand_sign == "+") {
            genomic_start <- window_start_bp + local_start_bp - 1L
            genomic_end <- window_start_bp + local_end_bp - 1L
        } else {
            genomic_start <- window_end_bp - local_end_bp + 1L
            genomic_end <- window_end_bp - local_start_bp + 1L
        }

        coord_keys <- paste(genomic_start, genomic_end, strand_sign, sep = ":")
        is_novel <- !coord_keys %in% prodigal_coord_keys
        if (!any(is_novel)) {
            next
        }

        genomic_start <- genomic_start[is_novel]
        genomic_end <- genomic_end[is_novel]
        local_start_bp <- local_start_bp[is_novel]
        local_end_bp <- local_end_bp[is_novel]
        peptide_lengths <- peptide_lengths[is_novel]

        translated_peps <- character(length(local_start_bp))
        batch_starts <- seq.int(
            1L, length(local_start_bp),
            by = translate_batch_size
        )
        for (batch_begin in batch_starts) {
            batch_finish <- min(
                length(local_start_bp),
                batch_begin + translate_batch_size - 1L
            )
            batch_idx <- seq.int(batch_begin, batch_finish)
            dna_views <- Biostrings::DNAStringSet(
                Biostrings::Views(
                    window_dna_seq,
                    start = local_start_bp[batch_idx],
                    end = local_end_bp[batch_idx] - 3L
                )
            )
            translated_peps[batch_idx] <- as.character(
                Biostrings::translate(dna_views, if.fuzzy.codon = "X"),
                use.names = FALSE
            )
        }
        substr(translated_peps, 1L, 1L) <- "M"

        frame_results[[frame_offset + 1L]] <- data.frame(
            seqnames = rep(contig_name, length(translated_peps)),
            start = genomic_start,
            end = genomic_end,
            strand = rep(strand_sign, length(translated_peps)),
            aa_sequence = translated_peps,
            seq_length = peptide_lengths,
            stringsAsFactors = FALSE
        )
    }

    dplyr::bind_rows(frame_results)
}

rescue_local_six_frame_orfs <- function(
    contig_dna_seq,
    contig_name,
    anchor_ranges,
    prodigal_ranges,
    genome_id,
    window_size = 10000L,
    min_aa = 20L,
    max_aa = 110L
) {
    contig_length_bp <- length(contig_dna_seq)
    search_windows <- GenomicRanges::resize(
        anchor_ranges,
        width = 2L * window_size + BiocGenerics::width(anchor_ranges),
        fix = "center",
        ignore.strand = TRUE
    )
    search_windows <- GenomicRanges::reduce(
        search_windows,
        ignore.strand = TRUE
    )
    BiocGenerics::start(search_windows) <- pmax(
        1L, BiocGenerics::start(search_windows)
    )
    BiocGenerics::end(search_windows) <- pmin(
        contig_length_bp, BiocGenerics::end(search_windows)
    )
    if (length(search_windows) == 0L) {
        return(GenomicRanges::GRanges())
    }

    prodigal_coord_keys <- paste(
        BiocGenerics::start(prodigal_ranges),
        BiocGenerics::end(prodigal_ranges),
        as.character(BiocGenerics::strand(prodigal_ranges)),
        sep = ":"
    )

    window_tables <- vector("list", length(search_windows))
    for (win_idx in seq_along(search_windows)) {
        win_start <- BiocGenerics::start(search_windows)[win_idx]
        win_end <- BiocGenerics::end(search_windows)[win_idx]
        win_dna <- Biostrings::subseq(
            contig_dna_seq,
            start = win_start,
            end = win_end
        )
        window_tables[[win_idx]] <- dplyr::bind_rows(
            scan_oriented_six_frame_window(
                win_dna, "+", win_start, win_end,
                contig_name, prodigal_coord_keys, min_aa, max_aa
            ),
            scan_oriented_six_frame_window(
                Biostrings::reverseComplement(win_dna), "-", win_start, win_end,
                contig_name, prodigal_coord_keys, min_aa, max_aa
            )
        )
    }

    rescued_table <- dplyr::bind_rows(window_tables)
    if (nrow(rescued_table) == 0L) {
        return(GenomicRanges::GRanges())
    }

    rescued_table <- rescued_table[
        order(
            rescued_table[["start"]],
            rescued_table[["end"]],
            rescued_table[["strand"]]
        ),
        ,
        drop = FALSE
    ]
    dedup_key <- paste(
        rescued_table[["start"]],
        rescued_table[["end"]],
        rescued_table[["strand"]],
        sep = ":"
    )
    rescued_table <- rescued_table[!duplicated(dedup_key), , drop = FALSE]

    rescued_ids <- paste0(
        contig_name, "_sORF_", rescued_table[["start"]], "_",
        rescued_table[["end"]], "_",
        ifelse(rescued_table[["strand"]] == "+", "plus", "minus")
    )
    count_rescued <- nrow(rescued_table)

    rescued_ranges <- GenomicRanges::GRanges(
        seqnames = rescued_table[["seqnames"]],
        ranges = IRanges::IRanges(
            start = rescued_table[["start"]],
            end = rescued_table[["end"]]
        ),
        strand = rescued_table[["strand"]]
    )
    S4Vectors::mcols(rescued_ranges) <- S4Vectors::DataFrame(
        gff_feature_id = rescued_ids,
        protein_id = rescued_ids,
        genome_id = rep(genome_id, count_rescued),
        start_type = rep("rescued", count_rescued),
        prediction_source = rep("six_frame_rescue", count_rescued),
        rescued_aa = rescued_table[["aa_sequence"]]
    )
    rescued_ranges
}

resolve_single_genome_anchors <- function(
    prodigal_ranges,
    significant_hmms,
    hmm_manifest,
    max_distance = 10000L,
    max_orf_width = 450L
) {
    observed_roles <- classify_hmm_profile_roles(
        significant_hmms[["query_name"]]
    )
    maturases <- unique(c(
        hmm_manifest[["core_maturases"]],
        observed_roles[["core_maturases"]]
    ))
    fused_anchors <- unique(c(
        hmm_manifest[["fused_anchors"]],
        observed_roles[["fused_anchors"]]
    ))
    precursors <- unique(c(
        hmm_manifest[["precursor_domains"]],
        observed_roles[["precursor_domains"]]
    ))
    recognition <- unique(c(
        hmm_manifest[["recognition_rre"]],
        observed_roles[["recognition_rre"]]
    ))
    defense <- unique(c(
        hmm_manifest[["defense_transport"]],
        observed_roles[["defense_transport"]]
    ))
    accessories <- unique(c(recognition, defense))

    sig_targets <- significant_hmms[["target_name"]]
    sig_queries <- significant_hmms[["query_name"]]
    sig_evals <- significant_hmms[["evalue_full"]]

    precursor_domain_orfs <- unique(sig_targets[sig_queries %in% precursors])
    accessory_orfs <- unique(sig_targets[sig_queries %in% accessories])

    maturase_mask <- sig_queries %in% maturases
    all_maturase_hits <- significant_hmms[maturase_mask, , drop = FALSE]
    maturase_hits <- all_maturase_hits
    if (nrow(maturase_hits) > 0L) {
        lanc_orfs <- unique(
            sig_targets[
                sig_queries == hmm_manifest[["lanthipeptide_lanc_model"]]
            ]
        )
        class34_models <- hmm_manifest[["lanthipeptide_class34_models"]]
        keep_class34 <- !(maturase_hits[["query_name"]] %in% class34_models) |
            (maturase_hits[["target_name"]] %in% lanc_orfs)
        maturase_hits <- maturase_hits[keep_class34, , drop = FALSE]
    }
    core_maturase_orfs <- unique(maturase_hits[["target_name"]])

    if (length(core_maturase_orfs) > 0L) {
        comp_rx <- stringr::regex(
            hmm_manifest[["maturase_competitor_regex"]],
            ignore_case = TRUE
        )
        ripp_eval_split <- split(
            maturase_hits[["evalue_full"]],
            maturase_hits[["target_name"]]
        )
        ripp_min_evals <- vapply(ripp_eval_split, min, numeric(1L))
        comp_mask <- (sig_targets %in% core_maturase_orfs) &
            stringr::str_detect(sig_queries, comp_rx)
        if (any(comp_mask)) {
            comp_hits <- significant_hmms[comp_mask, , drop = FALSE]
            comp_split <- split(
                comp_hits[["evalue_full"]],
                comp_hits[["target_name"]]
            )
            comp_min_evals <- vapply(comp_split, min, numeric(1L))
            shared_names <- intersect(
                names(comp_min_evals),
                names(ripp_min_evals)
            )
            vetoed <- shared_names[
                (comp_min_evals[shared_names] * 100) <
                    ripp_min_evals[shared_names]
            ]
            core_maturase_orfs <- setdiff(core_maturase_orfs, vetoed)
        }
    }

    if (length(core_maturase_orfs) > 0L && nrow(all_maturase_hits) > 0L) {
        mat_by_target <- split(
            all_maturase_hits[["query_name"]],
            all_maturase_hits[["target_name"]]
        )
        lasso_only <- names(mat_by_target)[
            vapply(
                mat_by_target,
                function(model_vec) all(model_vec == "PGAP_lasso_peptidase"),
                logical(1L)
            )
        ]
        lasso_only <- intersect(lasso_only, core_maturase_orfs)
        if (length(lasso_only) > 0L) {
            prodigal_pids <- S4Vectors::mcols(prodigal_ranges)[["protein_id"]]
            lasso_ranges <- prodigal_ranges[prodigal_pids %in% lasso_only]
            partner_models <- c(
                maturases, fused_anchors, precursors, recognition
            )
            partner_ids <- unique(sig_targets[
                (sig_queries != "PGAP_lasso_peptidase") &
                    (sig_queries %in% partner_models) &
                    !(sig_targets %in% lasso_only)
            ])
            partner_ranges <- prodigal_ranges[prodigal_pids %in% partner_ids]
            if (length(partner_ranges) == 0L) {
                core_maturase_orfs <- setdiff(core_maturase_orfs, lasso_only)
            } else {
                partner_dist <- GenomicRanges::distanceToNearest(
                    lasso_ranges,
                    partner_ranges,
                    ignore.strand = TRUE
                )
                has_partner <- rep(FALSE, length(lasso_ranges))
                has_partner[S4Vectors::queryHits(partner_dist)] <-
                    S4Vectors::mcols(partner_dist)[["distance"]] <= max_distance
                orphan_lasso <- S4Vectors::mcols(lasso_ranges)[[
                    "protein_id"
                ]][!has_partner]
                core_maturase_orfs <- setdiff(core_maturase_orfs, orphan_lasso)
            }
        }
    }

    prodigal_pids <- S4Vectors::mcols(prodigal_ranges)[["protein_id"]]
    prodigal_widths <- BiocGenerics::width(prodigal_ranges)

    strict_mask <- (prodigal_pids %in% core_maturase_orfs) &
        ((prodigal_widths > max_orf_width) |
            !(prodigal_pids %in% precursor_domain_orfs))
    strict_ranges <- prodigal_ranges[strict_mask]
    if (length(strict_ranges) > 0L) {
        S4Vectors::mcols(strict_ranges)[["anchor_role"]] <- "strict_maturase"
    }

    fused_orfs <- unique(sig_targets[sig_queries %in% fused_anchors])
    strict_pids <- if (length(strict_ranges) > 0L) {
        S4Vectors::mcols(strict_ranges)[["protein_id"]]
    } else {
        character()
    }
    fused_ranges <- prodigal_ranges[
        (prodigal_pids %in% fused_orfs) & !(prodigal_pids %in% strict_pids)
    ]
    if (length(fused_ranges) > 0L) {
        S4Vectors::mcols(fused_ranges)[["anchor_role"]] <-
            "fused_self_modifying_ripp"
    }

    fused_pids <- if (length(fused_ranges) > 0L) {
        S4Vectors::mcols(fused_ranges)[["protein_id"]]
    } else {
        character()
    }
    seed_mask <- (prodigal_widths <= max_orf_width) &
        (prodigal_pids %in% precursor_domain_orfs) &
        !(prodigal_pids %in% c(strict_pids, fused_pids))
    precursor_seed_ranges <- prodigal_ranges[seed_mask]
    if (
        length(precursor_seed_ranges) > 0L &&
        (length(strict_ranges) + length(fused_ranges)) > 0L
    ) {
        primary_anchors <- c(strict_ranges, fused_ranges)
        seed_dist <- GenomicRanges::distanceToNearest(
            precursor_seed_ranges,
            primary_anchors,
            ignore.strand = TRUE
        )
        far_from_primary <- rep(TRUE, length(precursor_seed_ranges))
        far_from_primary[S4Vectors::queryHits(seed_dist)] <-
            S4Vectors::mcols(seed_dist)[["distance"]] > max_distance
        precursor_seed_ranges <- precursor_seed_ranges[far_from_primary]
    }
    if (length(precursor_seed_ranges) > 0L) {
        S4Vectors::mcols(precursor_seed_ranges)[["anchor_role"]] <-
            "precursor_hmm_seeded"
    }

    anchor_ranges <- c(strict_ranges, fused_ranges, precursor_seed_ranges)
    if (length(anchor_ranges) == 0L) {
        c39_rx <- stringr::regex(
            hmm_manifest[["c39_rre_fallback_regex"]],
            ignore_case = TRUE
        )
        c39_mask <- stringr::str_detect(sig_queries, c39_rx) &
            (sig_queries %in% accessories)
        c39_orfs <- unique(sig_targets[c39_mask])
        anchor_ranges <- prodigal_ranges[
            (prodigal_pids %in% c39_orfs) & (prodigal_widths > max_orf_width)
        ]
        if (length(anchor_ranges) > 0L) {
            S4Vectors::mcols(anchor_ranges)[["anchor_role"]] <-
                "accessory_c39_rre_seeded"
        } else {
            efflux_tbl <- hmm_manifest[["efflux_adaptors"]]
            if (nrow(efflux_tbl) > 0L) {
                efflux_mask <- (
                    sig_queries %in% efflux_tbl[["query_name"]]
                ) &
                    (significant_hmms[["hmm_coverage"]] >=
                        efflux_tbl[["min_hmm_coverage"]][1L]) &
                    (significant_hmms[["target_length_aa"]] >=
                        efflux_tbl[["min_protein_length_aa"]][1L]) &
                    (sig_evals < efflux_tbl[["max_evalue"]][1L])
                efflux_orfs <- unique(sig_targets[efflux_mask])
                if (length(efflux_orfs) > 0L) {
                    anchor_ranges <- prodigal_ranges[
                        prodigal_pids %in% efflux_orfs
                    ]
                    if (length(anchor_ranges) > 0L) {
                        S4Vectors::mcols(anchor_ranges)[["anchor_role"]] <-
                            efflux_tbl[["assigned_anchor_role"]][1L]
                        accessory_orfs <- unique(
                            c(accessory_orfs, efflux_orfs)
                        )
                    }
                }
            }
        }
    }

    ycao_orfs <- unique(
        sig_targets[sig_queries %in% c("YcaO", "PGAP_TOMM_cyclo_SagD")]
    )

    list(
        anchor_ranges = anchor_ranges,
        strict_ranges = strict_ranges,
        fused_orfs = fused_orfs,
        precursor_domain_orfs = precursor_domain_orfs,
        accessory_orfs = accessory_orfs,
        ycao_orfs = ycao_orfs
    )
}

extract_single_genome_candidates <- function(
    genome_entry,
    hmm_manifest,
    max_distance = 10000L,
    max_ycao_distance = 15000L,
    max_orf_width = 450L
) {
    prodigal_ranges <- genome_entry[["prodigal_ranges"]]
    domtbl_table <- genome_entry[["domtbl"]]
    if (length(prodigal_ranges) == 0L || nrow(domtbl_table) == 0L) {
        return(GenomicRanges::GRanges())
    }

    significant_hmms <- domtbl_table[
        domtbl_table[["evalue_full"]] < 1e-5,
        ,
        drop = FALSE
    ]
    if (nrow(significant_hmms) == 0L) {
        return(GenomicRanges::GRanges())
    }

    anchor_info <- resolve_single_genome_anchors(
        prodigal_ranges = prodigal_ranges,
        significant_hmms = significant_hmms,
        hmm_manifest = hmm_manifest,
        max_distance = max_distance,
        max_orf_width = max_orf_width
    )
    anchor_ranges <- anchor_info[["anchor_ranges"]]
    if (length(anchor_ranges) == 0L) {
        return(GenomicRanges::GRanges())
    }

    anchor_meta <- S4Vectors::mcols(anchor_ranges)
    non_precursor_anchors <- anchor_meta[["protein_id"]][
        anchor_meta[["anchor_role"]] %in%
            c("strict_maturase", "accessory_c39_rre_seeded")
    ]
    prodigal_pids <- S4Vectors::mcols(prodigal_ranges)[["protein_id"]]
    pool_mask <- (BiocGenerics::width(prodigal_ranges) <= max_orf_width &
        !(prodigal_pids %in% non_precursor_anchors)) |
        (prodigal_pids %in% anchor_info[["fused_orfs"]])
    candidate_pool <- prodigal_ranges[pool_mask]
    if (length(candidate_pool) > 0L) {
        S4Vectors::mcols(candidate_pool)[["rescued_aa"]] <- NA_character_
        S4Vectors::mcols(candidate_pool)[["prediction_source"]] <- "prodigal"
    }

    strict_ranges <- anchor_info[["strict_ranges"]]
    if (length(strict_ranges) > 0L) {
        dna_set <- read_named_dna_set(genome_entry[["fasta_path"]])
        anchored_contigs <- as.character(
            unique(GenomeInfoDb::seqnames(strict_ranges))
        )
        rescued_list <- vector("list", length(anchored_contigs))
        for (contig_idx in seq_along(anchored_contigs)) {
            contig_name <- anchored_contigs[contig_idx]
            if (!contig_name %in% names(dna_set)) {
                next
            }
            strict_sub <- strict_ranges[
                as.character(GenomeInfoDb::seqnames(strict_ranges)) ==
                    contig_name
            ]
            prod_sub <- prodigal_ranges[
                as.character(GenomeInfoDb::seqnames(prodigal_ranges)) ==
                    contig_name
            ]
            rescued_list[[contig_idx]] <- rescue_local_six_frame_orfs(
                contig_dna_seq = dna_set[[contig_name]],
                contig_name = contig_name,
                anchor_ranges = strict_sub,
                prodigal_ranges = prod_sub,
                genome_id = genome_entry[["genome_id"]],
                window_size = max_distance,
                min_aa = 20L,
                max_aa = 110L
            )
        }
        non_empty_rescued <- Filter(
            function(item_ranges) length(item_ranges) > 0L,
            rescued_list
        )
        if (length(non_empty_rescued) > 0L) {
            merged_rescued <- combine_granges_list(non_empty_rescued)
            candidate_pool <- if (length(candidate_pool) > 0L) {
                combine_granges_list(list(candidate_pool, merged_rescued))
            } else {
                merged_rescued
            }
        }
    }

    if (length(candidate_pool) == 0L) {
        return(GenomicRanges::GRanges())
    }

    dist_hits <- GenomicRanges::distanceToNearest(
        candidate_pool,
        anchor_ranges,
        ignore.strand = TRUE
    )
    if (length(dist_hits) == 0L) {
        return(GenomicRanges::GRanges())
    }

    distances_bp <- S4Vectors::mcols(dist_hits)[["distance"]]
    nearest_idx <- S4Vectors::subjectHits(dist_hits)
    nearest_pids <- anchor_meta[["protein_id"]][nearest_idx]
    cand_sources <- S4Vectors::mcols(candidate_pool)[[
        "prediction_source"
    ]][S4Vectors::queryHits(dist_hits)]
    anchor_ycao <- nearest_pids %in% anchor_info[["ycao_orfs"]]

    keep_dist <- (distances_bp <= max_distance) |
        (cand_sources == "prodigal" &
            anchor_ycao &
            distances_bp <= max_ycao_distance)
    if (!any(keep_dist)) {
        return(GenomicRanges::GRanges())
    }

    kept_candidates <- candidate_pool[
        S4Vectors::queryHits(dist_hits)[keep_dist]
    ]
    kept_anchor_idx <- nearest_idx[keep_dist]
    kept_pids <- S4Vectors::mcols(kept_candidates)[["protein_id"]]
    kept_anchor_pids <- anchor_meta[["protein_id"]][kept_anchor_idx]

    S4Vectors::mcols(kept_candidates)[["distance_to_anchor_bp"]] <-
        as.integer(distances_bp[keep_dist])
    S4Vectors::mcols(kept_candidates)[["nearest_anchor_id"]] <- kept_anchor_pids
    S4Vectors::mcols(kept_candidates)[["evidence_precursor_hmm"]] <-
        kept_pids %in% anchor_info[["precursor_domain_orfs"]]
    S4Vectors::mcols(kept_candidates)[["anchor_role"]] <-
        anchor_meta[["anchor_role"]][kept_anchor_idx]
    S4Vectors::mcols(kept_candidates)[["anchor_is_ycao"]] <-
        kept_anchor_pids %in% anchor_info[["ycao_orfs"]]

    acc_ranges <- prodigal_ranges[
        prodigal_pids %in% anchor_info[["accessory_orfs"]]
    ]
    if (length(acc_ranges) > 0L) {
        acc_dist <- GenomicRanges::distanceToNearest(
            kept_candidates,
            acc_ranges,
            ignore.strand = TRUE
        )
        acc_bp <- rep(Inf, length(kept_candidates))
        acc_bp[S4Vectors::queryHits(acc_dist)] <-
            S4Vectors::mcols(acc_dist)[["distance"]]
        S4Vectors::mcols(kept_candidates)[["nearby_accessory_hmm"]] <-
            acc_bp <= 2000L
    } else {
        S4Vectors::mcols(kept_candidates)[["nearby_accessory_hmm"]] <- FALSE
    }

    kept_candidates
}

extract_upstream_rbs_windows <- function(candidate_table, loaded_inputs) {
    rbs_upstream_bp <- 15L
    rbs_downstream_bp <- 4L
    genome_groups <- split(
        seq_len(nrow(candidate_table)),
        candidate_table[["genome_id"]]
    )

    contig_len_vec <- rep(NA_integer_, nrow(candidate_table))
    rbs_avail_vec <- rep(FALSE, nrow(candidate_table))
    upstream_seq_vec <- rep(NA_character_, nrow(candidate_table))
    start_codon_vec <- rep(NA_character_, nrow(candidate_table))

    for (current_genome_id in names(genome_groups)) {
        row_indices <- genome_groups[[current_genome_id]]
        genome_entry <- loaded_inputs[["per_genome"]][[current_genome_id]]
        dna_set <- read_named_dna_set(genome_entry[["fasta_path"]])
        contig_groups <- split(
            row_indices,
            candidate_table[["seqnames"]][row_indices]
        )

        for (contig_name in names(contig_groups)) {
            if (!contig_name %in% names(dna_set)) {
                next
            }
            sub_indices <- contig_groups[[contig_name]]
            contig_dna <- dna_set[[contig_name]]
            contig_len <- length(contig_dna)
            contig_len_vec[sub_indices] <- as.integer(contig_len)

            sub_strand <- candidate_table[["strand"]][sub_indices]
            sub_start <- candidate_table[["start"]][sub_indices]
            sub_end <- candidate_table[["end"]][sub_indices]

            valid_plus <- (sub_strand == "+") &
                (sub_start - rbs_upstream_bp >= 1L) &
                (sub_start + 2L <= contig_len)
            if (any(valid_plus)) {
                plus_rows <- sub_indices[valid_plus]
                up_views <- Biostrings::Views(
                    contig_dna,
                    start = sub_start[valid_plus] - rbs_upstream_bp,
                    end = sub_start[valid_plus] - rbs_downstream_bp
                )
                start_views <- Biostrings::Views(
                    contig_dna,
                    start = sub_start[valid_plus],
                    end = sub_start[valid_plus] + 2L
                )
                rbs_avail_vec[plus_rows] <- TRUE
                upstream_seq_vec[plus_rows] <- stringr::str_to_upper(
                    as.character(up_views)
                )
                start_codon_vec[plus_rows] <- stringr::str_to_upper(
                    as.character(start_views)
                )
            }

            valid_minus <- (sub_strand == "-") &
                (sub_end + rbs_upstream_bp <= contig_len) &
                (sub_end - 2L >= 1L)
            if (any(valid_minus)) {
                minus_rows <- sub_indices[valid_minus]
                up_views <- Biostrings::Views(
                    contig_dna,
                    start = sub_end[valid_minus] + rbs_downstream_bp,
                    end = sub_end[valid_minus] + rbs_upstream_bp
                )
                start_views <- Biostrings::Views(
                    contig_dna,
                    start = sub_end[valid_minus] - 2L,
                    end = sub_end[valid_minus]
                )
                rbs_avail_vec[minus_rows] <- TRUE
                upstream_seq_vec[minus_rows] <- stringr::str_to_upper(
                    as.character(
                        Biostrings::reverseComplement(
                            Biostrings::DNAStringSet(up_views)
                        )
                    )
                )
                start_codon_vec[minus_rows] <- stringr::str_to_upper(
                    as.character(
                        Biostrings::reverseComplement(
                            Biostrings::DNAStringSet(start_views)
                        )
                    )
                )
            }
        }
    }

    unique_upstreams <- unique(stats::na.omit(upstream_seq_vec))
    rbs_lookup <- score_shine_dalgarno_rbs(unique_upstreams)
    match_idx <- match(upstream_seq_vec, rbs_lookup[["upstream_seq"]])

    rbs_scores <- tidyr::replace_na(rbs_lookup[["rbs_score"]][match_idx], 0)
    data.frame(
        contig_length_bp = contig_len_vec,
        rbs_available = rbs_avail_vec,
        upstream_seq = upstream_seq_vec,
        start_codon = start_codon_vec,
        rbs_motif_class = rbs_lookup[["rbs_motif_class"]][match_idx],
        rbs_spacer = rbs_lookup[["rbs_spacer"]][match_idx],
        rbs_purine_fraction = rbs_lookup[["rbs_purine_fraction"]][match_idx],
        rbs_score = rbs_scores,
        stringsAsFactors = FALSE
    )
}

detect_tandem_arrays_on_contig <- function(contig_table) {
    count_candidates <- nrow(contig_table)
    contig_table[["tandem_array_id"]] <- NA_character_
    contig_table[["tandem_array_size"]] <- 1L
    if (count_candidates < 2L) {
        return(contig_table)
    }

    tandem_window_bp <- 15000L
    minimum_tandem_identity <- 0.40
    minimum_tandem_coverage <- 0.65
    minimum_tandem_members <- 2L

    contig_table <- contig_table[order(contig_table[["start"]]), , drop = FALSE]
    orf_starts <- contig_table[["start"]]
    orf_ends <- contig_table[["end"]]
    orf_seqs <- contig_table[["amino_acid_seq"]]
    orf_lengths <- contig_table[["seq_length"]]

    right_bounds <- findInterval(orf_starts + tandem_window_bp, orf_starts)
    edge_from_list <- list()
    edge_to_list <- list()

    for (first_idx in seq_len(count_candidates - 1L)) {
        last_idx <- right_bounds[first_idx]
        if (last_idx <= first_idx) {
            next
        }
        downstream_idx <- seq.int(first_idx + 1L, last_idx)
        pair_span <- pmax(orf_ends[first_idx], orf_ends[downstream_idx]) -
            pmin(orf_starts[first_idx], orf_starts[downstream_idx]) + 1L
        pair_overlap <- pmin(orf_ends[first_idx], orf_ends[downstream_idx]) -
            pmax(orf_starts[first_idx], orf_starts[downstream_idx]) + 1L
        len_ratio <- pmin(orf_lengths[first_idx], orf_lengths[downstream_idx]) /
            pmax(orf_lengths[first_idx], orf_lengths[downstream_idx])

        eligible_mask <- (pair_span <= tandem_window_bp) &
            (pair_overlap <= 15L) &
            (len_ratio >= minimum_tandem_coverage)
        if (!any(eligible_mask)) {
            next
        }
        neighbor_idx <- downstream_idx[eligible_mask]

        align_batch <- pwalign::pairwiseAlignment(
            pattern = Biostrings::AAStringSet(orf_seqs[neighbor_idx]),
            subject = Biostrings::AAString(orf_seqs[first_idx]),
            type = "global",
            substitutionMatrix = "BLOSUM62",
            gapOpening = 10,
            gapExtension = 1
        )
        match_cnt <- pwalign::nmatch(align_batch)
        mismatch_cnt <- pwalign::nmismatch(align_batch)
        paired_cols <- match_cnt + mismatch_cnt
        union_cols <- orf_lengths[first_idx] + orf_lengths[neighbor_idx] -
            paired_cols

        ident_vals <- ifelse(union_cols > 0L, match_cnt / union_cols, 0)
        cov_vals <- pmin(
            paired_cols / orf_lengths[first_idx],
            paired_cols / orf_lengths[neighbor_idx]
        )
        passes_sim <- (ident_vals >= minimum_tandem_identity) &
            (cov_vals >= minimum_tandem_coverage)
        if (any(passes_sim)) {
            passing_neighbors <- neighbor_idx[passes_sim]
            edge_from_list[[length(edge_from_list) + 1L]] <- rep.int(
                first_idx, length(passing_neighbors)
            )
            edge_to_list[[length(edge_to_list) + 1L]] <- passing_neighbors
        }
    }

    if (length(edge_from_list) > 0L) {
        edge_frame <- data.frame(
            from = unlist(edge_from_list, use.names = FALSE),
            to = unlist(edge_to_list, use.names = FALSE)
        )
        sim_graph <- igraph::graph_from_data_frame(
            edge_frame,
            directed = FALSE,
            vertices = data.frame(name = seq_len(count_candidates))
        )
        comp_info <- igraph::components(sim_graph)
        comp_sizes <- comp_info[["csize"]][comp_info[["membership"]]]
        contig_table[["tandem_array_size"]] <- as.integer(comp_sizes)
        in_array <- comp_sizes >= minimum_tandem_members
        if (any(in_array)) {
            contig_table[["tandem_array_id"]][in_array] <- paste0(
                contig_table[["genome_id"]][in_array], "|",
                contig_table[["seqnames"]][in_array], "|arr",
                comp_info[["membership"]][in_array]
            )
        }
    }

    contig_table
}

compute_base_candidate_features <- function(
    candidate_ranges,
    loaded_inputs,
    bp_param = BiocParallel::SerialParam()
) {
    if (length(candidate_ranges) == 0L) {
        return(tibble::tibble())
    }

    meta_cols <- S4Vectors::mcols(candidate_ranges)
    genome_vec <- as.character(meta_cols[["genome_id"]])
    prot_vec <- as.character(meta_cols[["protein_id"]])
    gff_id_vec <- as.character(meta_cols[["gff_feature_id"]])

    primary_key <- paste0(genome_vec, "::", prot_vec)
    fallback_key <- paste0(genome_vec, "::", gff_id_vec)
    proteome_vec <- loaded_inputs[["proteome_lookup"]]
    matched_primary <- unname(proteome_vec[primary_key])
    matched_fallback <- unname(proteome_vec[fallback_key])
    matched_rescued <- stringr::str_remove(
        as.character(meta_cols[["rescued_aa"]]),
        "\\*$"
    )

    aa_sequences <- ifelse(
        !is.na(matched_primary), matched_primary,
        ifelse(!is.na(matched_fallback), matched_fallback, matched_rescued)
    )
    aa_clean <- stringr::str_remove(aa_sequences, "\\*$")
    seq_length <- stringr::str_length(aa_clean)
    anchor_role <- as.character(meta_cols[["anchor_role"]])

    plausible_len <- !is.na(aa_clean) &
        nzchar(aa_clean) &
        ((seq_length >= 20L & seq_length <= 150L) |
            (seq_length >= 20L &
                (anchor_role %in% "fused_self_modifying_ripp")))

    if (!any(plausible_len)) {
        return(tibble::tibble())
    }

    kept_ranges <- candidate_ranges[plausible_len]
    kept_meta <- S4Vectors::mcols(kept_ranges)
    aa_clean <- aa_clean[plausible_len]
    seq_length <- seq_length[plausible_len]
    anchor_role <- as.character(kept_meta[["anchor_role"]])
    prot_id <- as.character(kept_meta[["protein_id"]])
    nearest_anchor_id <- as.character(kept_meta[["nearest_anchor_id"]])
    dist_to_core <- as.integer(kept_meta[["distance_to_anchor_bp"]])
    is_prec_hmm <- kept_meta[["evidence_precursor_hmm"]] %in% TRUE
    nearby_acc <- kept_meta[["nearby_accessory_hmm"]] %in% TRUE
    pred_source <- as.character(kept_meta[["prediction_source"]])

    count_cys <- stringr::str_count(aa_clean, "(?i)C")
    count_ser <- stringr::str_count(aa_clean, "(?i)S")
    count_thr <- stringr::str_count(aa_clean, "(?i)T")
    density_st <- (count_ser + count_thr) / seq_length
    count_hydro <- stringr::str_count(aa_clean, "(?i)[AILMFWVY]")
    hydro_frac <- count_hydro / seq_length
    hydro_n20 <- stringr::str_count(
        stringr::str_sub(aa_clean, 1L, 20L),
        "(?i)[AILMFWVY]"
    ) / pmin(seq_length, 20L)

    likely_sp <- hydro_n20 >= 0.60
    likely_hydro_core <- (hydro_frac >= 0.45) & !likely_sp

    has_gg <- stringr::str_detect(aa_clean, "(?i)^.{9,49}G[GAS].{8,}$") &
        stringr::str_detect(stringr::str_sub(aa_clean, 1L, 50L), "(?i)[ED]")
    has_sacti <- (count_cys >= 2L) & (count_cys <= 12L) &
        ((count_ser + count_thr) >= 1L)
    has_lanthi <- ((density_st >= 0.20) & (count_cys >= 1L) &
        ((count_ser + count_thr) >= 3L)) |
        ((density_st >= 0.14) & (count_cys >= 1L) &
            stringr::str_detect(aa_clean, "(?i)[ST].{2}[ST].{2,5}C"))
    has_cyano <- stringr::str_detect(
        aa_clean,
        "(?i)G[A-Z][DE][A-Z]{2,20}[CSTP]{2,}"
    )

    is_fused <- (anchor_role %in% "fused_self_modifying_ripp") &
        (prot_id == nearest_anchor_id)
    is_self_seeded <- (anchor_role %in%
        c("fused_self_modifying_ripp", "precursor_hmm_seeded")) &
        (prot_id == nearest_anchor_id)
    near_500 <- !is_self_seeded & !is.na(dist_to_core) & (dist_to_core <= 500L)
    near_2000 <- !is_self_seeded & !is.na(dist_to_core) &
        (dist_to_core > 500L) & (dist_to_core <= 2000L)

    comp_score <- 2L * as.integer(has_lanthi | has_sacti)
    arch_score <- 1L * as.integer(has_cyano) +
        1L * as.integer(has_gg) +
        3L * as.integer(is_prec_hmm) +
        3L * as.integer(is_fused)
    ctx_score <- 3L * as.integer(near_500) +
        1L * as.integer(near_2000) +
        1L * as.integer(nearby_acc)
    hydro_pen <- ifelse(
        is_prec_hmm,
        0L,
        (3L * as.integer(likely_sp)) + (1L * as.integer(likely_hydro_core))
    )
    rescue_pen <- as.integer(pred_source %in% "six_frame_rescue")
    total_score <- comp_score + arch_score + ctx_score - hydro_pen - rescue_pen

    base_tbl <- tibble::tibble(
        genome_id = as.character(kept_meta[["genome_id"]]),
        protein_id = prot_id,
        gff_feature_id = as.character(kept_meta[["gff_feature_id"]]),
        candidate_uuid = primary_key[plausible_len],
        prediction_source = pred_source,
        start_type = as.character(kept_meta[["start_type"]]),
        seqnames = as.character(GenomeInfoDb::seqnames(kept_ranges)),
        start = as.integer(BiocGenerics::start(kept_ranges)),
        end = as.integer(BiocGenerics::end(kept_ranges)),
        strand = as.character(BiocGenerics::strand(kept_ranges)),
        amino_acid_seq = aa_clean,
        seq_length = as.integer(seq_length),
        plausible_length = TRUE,
        distance_to_anchor_bp = dist_to_core,
        nearest_anchor_id = nearest_anchor_id,
        anchor_role = anchor_role,
        anchor_is_ycao = kept_meta[["anchor_is_ycao"]] %in% TRUE,
        evidence_precursor_hmm = is_prec_hmm,
        nearby_accessory_hmm = nearby_acc,
        count_cysteine = count_cys,
        count_serine = count_ser,
        count_threonine = count_thr,
        density_ser_thr = density_st,
        count_hydrophobic = count_hydro,
        hydrophobic_fraction = hydro_frac,
        hydrophobic_n20 = hydro_n20,
        likely_signal_peptide = likely_sp,
        likely_hydrophobic_core = likely_hydro_core,
        has_double_glycine_motif = has_gg,
        has_sactipeptide_composition = has_sacti,
        has_lanthipeptide_composition = has_lanthi,
        has_cyanobactin_motif = has_cyano,
        is_fused_anchor = is_fused,
        is_self_seeded = is_self_seeded,
        near_500 = near_500,
        near_2000 = near_2000,
        composition_score = comp_score,
        architecture_score = arch_score,
        context_score = ctx_score,
        hydrophobic_penalty = hydro_pen,
        rescue_penalty = rescue_pen,
        total_score = total_score
    )

    rbs_cols <- extract_upstream_rbs_windows(base_tbl, loaded_inputs)
    for (col_name in colnames(rbs_cols)) {
        base_tbl[[col_name]] <- rbs_cols[[col_name]]
    }

    rbs_score_vec <- base_tbl[["rbs_score"]]
    base_tbl[["rbs_bonus"]] <- ifelse(
        rbs_score_vec >= 0.70, 2L,
        ifelse(rbs_score_vec >= 0.45, 1L, 0L)
    )
    base_tbl[["score_base"]] <- base_tbl[["total_score"]]
    pre_tandem <- base_tbl[["score_base"]] + base_tbl[["rbs_bonus"]]
    stop_coord <- ifelse(
        base_tbl[["strand"]] == "+",
        base_tbl[["end"]],
        base_tbl[["start"]]
    )

    ord_idx <- order(
        base_tbl[["genome_id"]],
        base_tbl[["seqnames"]],
        base_tbl[["strand"]],
        -(base_tbl[["prediction_source"]] != "six_frame_rescue"),
        -pre_tandem,
        -rbs_score_vec,
        -base_tbl[["seq_length"]]
    )
    base_tbl <- base_tbl[ord_idx, , drop = FALSE]
    stop_dedup_key <- paste(
        base_tbl[["genome_id"]],
        base_tbl[["seqnames"]],
        base_tbl[["strand"]],
        stop_coord[ord_idx],
        sep = "::"
    )
    base_tbl <- base_tbl[!duplicated(stop_dedup_key), , drop = FALSE]

    align_mask <- !is.na(base_tbl[["amino_acid_seq"]]) &
        base_tbl[["plausible_length"]] &
        (base_tbl[["distance_to_anchor_bp"]] <= 10000L) &
        ((base_tbl[["prediction_source"]] != "six_frame_rescue") |
            (((base_tbl[["composition_score"]] +
                base_tbl[["architecture_score"]]) >= 2L) &
                !(base_tbl[["likely_signal_peptide"]] %in% TRUE)))

    base_tbl[["tandem_array_id"]] <- NA_character_
    base_tbl[["tandem_array_size"]] <- 1L
    if (any(align_mask)) {
        align_sub <- base_tbl[
            align_mask,
            c(
                "candidate_uuid", "genome_id", "seqnames",
                "start", "end", "strand", "amino_acid_seq", "seq_length"
            ),
            drop = FALSE
        ]
        split_keys <- paste0(
            align_sub[["genome_id"]], "::", align_sub[["seqnames"]]
        )
        contig_splits <- split(align_sub, split_keys)
        tandem_list <- BiocParallel::bplapply(
            contig_splits,
            detect_tandem_arrays_on_contig,
            BPPARAM = bp_param
        )
        tandem_tbl <- dplyr::bind_rows(tandem_list)
        match_idx <- match(
            base_tbl[["candidate_uuid"]],
            tandem_tbl[["candidate_uuid"]]
        )
        base_tbl[["tandem_array_id"]] <- tandem_tbl[[
            "tandem_array_id"
        ]][match_idx]
        base_tbl[["tandem_array_size"]] <- tidyr::replace_na(
            tandem_tbl[["tandem_array_size"]][match_idx],
            1L
        )
    }

    base_tbl
}

#' Extract Anchored Candidate Precursor ORFs Across Assemblies
#'
#' Performs Stage-1 biosynthetic anchor resolution (canonical maturases, fused
#' self-modifying enzymes, precursor-HMM seeds, C39/RRE accessories, and the
#' length/coverage-gated \code{HH_YknX} efflux adaptor), rescues unannotated
#' six-frame short ORFs (20-110 aa) within +/-10 kb of strict maturase anchors,
#' scores upstream Shine-Dalgarno RBS windows, deduplicates alternative starts
#' sharing stop coordinates, and detects homologous tandem precursor arrays.
#'
#' @param loaded_inputs List returned by \code{\link{load_genome_inputs}}.
#' @param hmm_manifest List returned by \code{\link{load_default_hmm_manifest}}.
#' @param max_distance Integer radius in base pairs around anchors for general
#'     extraction and six-frame rescue (default \code{10000L}).
#' @param max_ycao_distance Integer Prodigal extraction radius in base pairs for
#'     YcaO and SagD cyclodehydratase anchors (default \code{15000L}).
#' @param max_orf_width Integer maximum nucleotide ORF length eligible for
#'     direct precursor pooling (default \code{450L}).
#' @param bp_param A \code{\link[BiocParallel]{BiocParallelParam}} backend.
#'
#' @return A \code{\link[tibble]{tibble}} of Stage-1 candidate ORFs ready for
#'     \code{\link{call_precursors}}.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' loaded_inputs <- load_genome_inputs(sample_sheet)
#' extract_anchored_candidates(loaded_inputs, load_default_hmm_manifest())
#' @export
extract_anchored_candidates <- function(
    loaded_inputs,
    hmm_manifest = load_default_hmm_manifest(),
    max_distance = 10000L,
    max_ycao_distance = 15000L,
    max_orf_width = 450L,
    bp_param = BiocParallel::SerialParam()
) {
    per_genome_list <- loaded_inputs[["per_genome"]]
    if (length(per_genome_list) == 0L) {
        return(tibble::tibble())
    }

    extracted_list <- BiocParallel::bplapply(
        per_genome_list,
        extract_single_genome_candidates,
        hmm_manifest = hmm_manifest,
        max_distance = max_distance,
        max_ycao_distance = max_ycao_distance,
        max_orf_width = max_orf_width,
        BPPARAM = bp_param
    )

    non_empty <- Filter(
        function(item_ranges) length(item_ranges) > 0L,
        extracted_list
    )
    if (length(non_empty) == 0L) {
        return(tibble::tibble())
    }

    combined_ranges <- combine_granges_list(non_empty)
    compute_base_candidate_features(
        candidate_ranges = combined_ranges,
        loaded_inputs = loaded_inputs,
        bp_param = bp_param
    )
}
