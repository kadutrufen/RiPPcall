compute_max_kd_18aa <- function(aa_sequences) {
    kd_scale <- c(
        I = 4.5, V = 4.2, L = 3.8, F = 2.8, C = 2.5, M = 1.9, A = 1.8,
        G = -0.4, T = -0.7, S = -0.8, W = -0.9, Y = -1.3, P = -1.6,
        H = -3.2, E = -3.5, Q = -3.5, D = -3.5, N = -3.5, K = -3.9, R = -4.5
    )
    vapply(
        aa_sequences,
        function(seq_str) {
            if (is.na(seq_str) || nchar(seq_str) < 18L) {
                return(0)
            }
            aa_chars <- strsplit(toupper(seq_str), "")[[1L]]
            kd_vals <- unname(kd_scale[aa_chars])
            kd_vals[is.na(kd_vals)] <- 0
            seq_n <- length(kd_vals)
            cum_kd <- c(0, cumsum(kd_vals))
            max((cum_kd[19L:(seq_n + 1L)] - cum_kd[1L:(seq_n - 17L)]) / 18)
        },
        numeric(1L)
    )
}

compute_domtbl_feature_sets <- function(
    domtbl_table,
    candidate_uuids,
    hmm_manifest
) {
    sig_domtbl <- domtbl_table[
        domtbl_table[["evalue_full"]] < 1e-5,
        ,
        drop = FALSE
    ]

    observed_roles <- classify_hmm_profile_roles(sig_domtbl[["query_name"]])
    all_maturases <- unique(c(
        hmm_manifest[["core_maturases"]],
        observed_roles[["core_maturases"]]
    ))
    all_fused <- unique(c(
        hmm_manifest[["fused_anchors"]],
        observed_roles[["fused_anchors"]]
    ))
    all_recognition <- unique(c(
        hmm_manifest[["recognition_rre"]],
        observed_roles[["recognition_rre"]]
    ))
    all_defense <- unique(c(
        hmm_manifest[["defense_transport"]],
        observed_roles[["defense_transport"]]
    ))
    all_curated_precursors <- unique(c(
        hmm_manifest[["all_curated_precursor_models"]],
        observed_roles[["precursor_domains"]]
    ))

    cand_sig <- sig_domtbl[
        sig_domtbl[["protein_uuid"]] %in% candidate_uuids,
        ,
        drop = FALSE
    ]
    true_prec_rx <- stringr::regex(
        hmm_manifest[["true_precursor_exemption_regex"]],
        ignore_case = TRUE
    )
    non_prec_rx <- stringr::regex(
        hmm_manifest[["non_precursor_domain_regex"]],
        ignore_case = TRUE
    )
    non_prec_uuids <- character()
    if (nrow(cand_sig) > 0L) {
        sig_by_uuid <- split(cand_sig[["query_name"]], cand_sig[["protein_uuid"]])
        is_non_prec <- vapply(
            sig_by_uuid,
            function(model_vec) {
                any(stringr::str_detect(model_vec, non_prec_rx)) &&
                    !any(stringr::str_detect(model_vec, true_prec_rx))
            },
            logical(1L)
        )
        non_prec_uuids <- names(sig_by_uuid)[is_non_prec]
    }

    sig_queries <- sig_domtbl[["query_name"]]
    sig_fn_uuids <- sig_domtbl[["protein_uuid"]]

    strong_prec_uuids <- unique(sig_fn_uuids[
        (sig_domtbl[["evalue_full"]] < 1e-10) &
            (sig_queries %in% all_curated_precursors)
    ])

    duf5972_uuids <- setdiff(
        unique(sig_fn_uuids[
            stringr::str_detect(
                sig_queries,
                stringr::regex("^DUF5972$", ignore_case = TRUE)
            )
        ]),
        non_prec_uuids
    )
    duf5976_uuids <- setdiff(
        unique(sig_fn_uuids[
            stringr::str_detect(
                sig_queries,
                stringr::regex("^DUF5976$|^DUF2232$|^DUF5989$", ignore_case = TRUE)
            )
        ]),
        non_prec_uuids
    )
    bact_lanti_models <- hmm_manifest[["promoted_leader_bacteriocin_lanti"]]
    bact_lanti_uuids <- setdiff(
        unique(sig_fn_uuids[sig_queries %in% bact_lanti_models]),
        non_prec_uuids
    )
    excluded_duf_uuids <- unique(sig_fn_uuids[
        sig_queries %in% hmm_manifest[["excluded_duf_models"]]
    ])

    weak_cyano_tbl <- tibble::tibble(
        candidate_uuid = character(),
        weak_band_cyanobactin_only = logical()
    )
    cyano_mask <- sig_queries %in% all_curated_precursors
    if (any(cyano_mask)) {
        cyano_sub <- sig_domtbl[cyano_mask, , drop = FALSE]
        cyano_by_uuid <- split(
            seq_len(nrow(cyano_sub)),
            cyano_sub[["protein_uuid"]]
        )
        weak_models <- hmm_manifest[["weak_band_cyanobactin_models"]]
        weak_flags <- vapply(
            cyano_by_uuid,
            function(idx_vec) {
                q_vec <- cyano_sub[["query_name"]][idx_vec]
                e_vec <- cyano_sub[["evalue_full"]][idx_vec]
                has_weak <- any(
                    (q_vec %in% weak_models) & (e_vec >= 1e-6) & (e_vec < 1e-5)
                )
                has_strong <- any((q_vec %in% weak_models) & (e_vec < 1e-6))
                has_other <- any(!(q_vec %in% weak_models) & (e_vec < 1e-5))
                has_weak && !has_strong && !has_other
            },
            logical(1L)
        )
        weak_cyano_tbl <- tibble::tibble(
            candidate_uuid = names(cyano_by_uuid),
            weak_band_cyanobactin_only = unname(weak_flags)
        )
    }

    graspetide_rx <- stringr::regex(
        hmm_manifest[["graspetide_anchor_regex"]],
        ignore_case = TRUE
    )
    graspetide_anchors <- unique(
        sig_fn_uuids[stringr::str_detect(sig_queries, graspetide_rx)]
    )

    cov_rx <- hmm_manifest[["canonical_maturase_cov_regex"]]
    mat_cov_tbl <- tibble::tibble(
        contig_anchor_key = character(),
        canonical_maturase_max_cov = numeric()
    )
    cov_mask <- stringr::str_detect(sig_queries, cov_rx)
    if (any(cov_mask)) {
        cov_sub <- sig_domtbl[cov_mask, , drop = FALSE]
        pair_key <- paste0(cov_sub[["protein_uuid"]], "||", cov_sub[["query_name"]])
        cov_by_pair <- split(cov_sub[["hmm_coverage"]], pair_key)
        pair_max <- vapply(cov_by_pair, max, numeric(1L), na.rm = TRUE)
        anchor_keys <- stringr::str_remove(names(pair_max), "\\|\\|.*$")
        max_by_anchor <- vapply(
            split(unname(pair_max), anchor_keys),
            max,
            numeric(1L),
            na.rm = TRUE
        )
        mat_cov_tbl <- tibble::tibble(
            contig_anchor_key = names(max_by_anchor),
            canonical_maturase_max_cov = unname(max_by_anchor)
        )
    }

    list(
        sig_domtbl_fn = sig_domtbl,
        all_maturases = all_maturases,
        non_precursor_domain_uuids = non_prec_uuids,
        strong_precursor_hmm_uuids = strong_prec_uuids,
        promoted_leader_uuids = unique(c(
            duf5972_uuids, duf5976_uuids, bact_lanti_uuids
        )),
        excluded_duf_uuids = excluded_duf_uuids,
        weak_cyano_tbl = weak_cyano_tbl,
        graspetide_anchors = graspetide_anchors,
        maturase_cov_tbl = mat_cov_tbl,
        wgk_anchor_uuids = unique(sig_fn_uuids[
            sig_queries %in% hmm_manifest[["wgk_rsam_anchor_models"]]
        ]),
        sagd_anchor_uuids = unique(sig_fn_uuids[
            sig_queries %in% hmm_manifest[["sagd_cyclodehydratase_models"]]
        ]),
        mbnc_anchor_uuids = unique(sig_fn_uuids[
            sig_queries %in% hmm_manifest[["mbnc_methanobactin_models"]]
        ])
    )
}

build_gff_coordinate_table <- function(loaded_inputs) {
    coord_list <- lapply(
        loaded_inputs[["per_genome"]],
        function(genome_entry) {
            prod_gr <- genome_entry[["prodigal_ranges"]]
            if (length(prod_gr) == 0L) {
                return(NULL)
            }
            tibble::tibble(
                genome_id = rep(genome_entry[["genome_id"]], length(prod_gr)),
                protein_id = S4Vectors::mcols(prod_gr)[["protein_id"]],
                seqnames = as.character(GenomeInfoDb::seqnames(prod_gr)),
                orf_start = as.integer(BiocGenerics::start(prod_gr)),
                orf_end = as.integer(BiocGenerics::end(prod_gr)),
                orf_strand = as.character(BiocGenerics::strand(prod_gr))
            )
        }
    )
    dplyr::bind_rows(coord_list)
}

add_same_strand_gg_paralog_identity <- function(candidate_table) {
    seed_anchors <- candidate_table[
        (candidate_table[["is_self_seeded"]] %in% TRUE) &
            (candidate_table[["anchor_role"]] == "precursor_hmm_seeded"),
        c("genome_id", "protein_id", "amino_acid_seq", "strand"),
        drop = FALSE
    ]
    if (nrow(seed_anchors) == 0L) {
        candidate_table[["same_strand_seed_full_id"]] <- 0
        return(candidate_table)
    }
    colnames(seed_anchors) <- c(
        "genome_id", "nearest_anchor_id", "anchor_aa", "anchor_strand"
    )

    elig_mask <- (candidate_table[["prediction_source"]] == "prodigal") &
        (candidate_table[["anchor_role"]] == "precursor_hmm_seeded") &
        !(candidate_table[["is_self_seeded"]] %in% TRUE) &
        !is.na(candidate_table[["distance_to_anchor_bp"]]) &
        (candidate_table[["distance_to_anchor_bp"]] <= 5000L) &
        (candidate_table[["has_double_glycine_motif"]] %in% TRUE) &
        (candidate_table[["rbs_bonus"]] == 2L) &
        !(candidate_table[["likely_signal_peptide"]] %in% TRUE)

    candidate_table[["same_strand_seed_full_id"]] <- 0
    if (!any(elig_mask)) {
        return(candidate_table)
    }

    elig_sub <- dplyr::inner_join(
        candidate_table[
            elig_mask,
            c(
                "candidate_uuid", "genome_id", "nearest_anchor_id",
                "amino_acid_seq", "strand"
            ),
            drop = FALSE
        ],
        seed_anchors,
        by = c("genome_id", "nearest_anchor_id"),
        relationship = "many-to-many"
    )
    elig_sub <- elig_sub[
        (elig_sub[["strand"]] == elig_sub[["anchor_strand"]]) &
            !is.na(elig_sub[["anchor_aa"]]),
        ,
        drop = FALSE
    ]
    if (nrow(elig_sub) == 0L) {
        return(candidate_table)
    }

    alignments <- pwalign::pairwiseAlignment(
        Biostrings::AAStringSet(elig_sub[["amino_acid_seq"]]),
        Biostrings::AAStringSet(elig_sub[["anchor_aa"]]),
        type = "global"
    )
    seed_id_vals <- pwalign::nmatch(alignments) /
        pmax(nchar(elig_sub[["amino_acid_seq"]]), nchar(elig_sub[["anchor_aa"]]))
    best_by_uuid <- vapply(
        split(seed_id_vals, elig_sub[["candidate_uuid"]]),
        max,
        numeric(1L)
    )
    match_idx <- match(names(best_by_uuid), candidate_table[["candidate_uuid"]])
    candidate_table[["same_strand_seed_full_id"]][match_idx] <-
        unname(best_by_uuid)
    candidate_table
}

enrich_scaffold_and_anchor_context <- function(
    candidate_table,
    loaded_inputs,
    dom_features,
    hmm_manifest
) {
    gff_coords <- build_gff_coordinate_table(loaded_inputs)
    anchor_coords <- gff_coords
    colnames(anchor_coords) <- c(
        "genome_id", "nearest_anchor_id", "anchor_seqnames",
        "anchor_start", "anchor_end", "anchor_strand"
    )

    enriched <- dplyr::left_join(
        candidate_table,
        anchor_coords,
        by = c("genome_id", "nearest_anchor_id")
    )
    same_strand <- !is.na(enriched[["anchor_strand"]]) &
        (enriched[["strand"]] == enriched[["anchor_strand"]])
    is_upstream <- ifelse(
        !same_strand | is.na(enriched[["anchor_start"]]),
        FALSE,
        ifelse(
            enriched[["strand"]] == "+",
            enriched[["end"]] <= enriched[["anchor_start"]],
            enriched[["start"]] >= enriched[["anchor_end"]]
        )
    )
    enriched[["same_strand_as_anchor"]] <- same_strand
    enriched[["is_upstream_of_anchor"]] <- is_upstream
    enriched[["nearest_anchor_uuid"]] <- paste0(
        enriched[["genome_id"]], "::", enriched[["nearest_anchor_id"]]
    )

    valid_anchors <- enriched[!is.na(enriched[["anchor_start"]]), , drop = FALSE]
    anchor_centers <- valid_anchors[
        !duplicated(valid_anchors[["nearest_anchor_uuid"]]),
        c(
            "genome_id", "nearest_anchor_id", "nearest_anchor_uuid",
            "anchor_seqnames", "anchor_start", "anchor_end"
        ),
        drop = FALSE
    ]

    nrps_rx <- stringr::regex(
        hmm_manifest[["nrps_pks_scaffold_regex"]],
        ignore_case = TRUE
    )
    dos_rx <- stringr::regex(
        hmm_manifest[["dos_scaffold_regex"]],
        ignore_case = TRUE
    )
    sig_domtbl <- dom_features[["sig_domtbl_fn"]]
    scaffold_mask <- stringr::str_detect(sig_domtbl[["query_name"]], nrps_rx) |
        stringr::str_detect(sig_domtbl[["query_name"]], dos_rx)

    enriched[["n_local_nrps_pks_domains"]] <- 0L
    enriched[["n_local_dos_domains"]] <- 0L
    if (any(scaffold_mask) && nrow(anchor_centers) > 0L) {
        scaff_hits <- sig_domtbl[
            scaffold_mask,
            c("genome_id", "target_name", "query_name"),
            drop = FALSE
        ]
        scaff_hits[["is_nrps"]] <- stringr::str_detect(
            scaff_hits[["query_name"]], nrps_rx
        )
        scaff_hits[["is_dos"]] <- stringr::str_detect(
            scaff_hits[["query_name"]], dos_rx
        )
        scaff_coords <- dplyr::inner_join(
            scaff_hits,
            gff_coords,
            by = c("genome_id", "target_name" = "protein_id"),
            relationship = "many-to-many"
        )
        if (nrow(scaff_coords) > 0L) {
            joined_scaff <- dplyr::inner_join(
                anchor_centers,
                scaff_coords[, c(
                    "genome_id", "seqnames", "orf_start", "orf_end",
                    "is_nrps", "is_dos"
                ), drop = FALSE],
                by = c("genome_id", "anchor_seqnames" = "seqnames"),
                relationship = "many-to-many"
            )
            dist_gap <- pmax(
                0L,
                pmax(
                    joined_scaff[["anchor_start"]],
                    joined_scaff[["orf_start"]]
                ) - pmin(
                    joined_scaff[["anchor_end"]],
                    joined_scaff[["orf_end"]]
                )
            )
            near_scaff <- joined_scaff[dist_gap <= 15000L, , drop = FALSE]
            if (nrow(near_scaff) > 0L) {
                nrps_cnt <- vapply(
                    split(
                        as.integer(near_scaff[["is_nrps"]]),
                        near_scaff[["nearest_anchor_uuid"]]
                    ),
                    sum,
                    integer(1L)
                )
                dos_cnt <- vapply(
                    split(
                        as.integer(near_scaff[["is_dos"]]),
                        near_scaff[["nearest_anchor_uuid"]]
                    ),
                    sum,
                    integer(1L)
                )
                nrps_targets <- intersect(
                    enriched[["nearest_anchor_uuid"]],
                    names(nrps_cnt)
                )
                has_nrps <- enriched[["nearest_anchor_uuid"]] %in% nrps_targets
                enriched[["n_local_nrps_pks_domains"]][has_nrps] <- unname(
                    nrps_cnt[enriched[["nearest_anchor_uuid"]][has_nrps]]
                )
                dos_targets <- intersect(
                    enriched[["nearest_anchor_uuid"]],
                    names(dos_cnt)
                )
                has_dos <- enriched[["nearest_anchor_uuid"]] %in% dos_targets
                enriched[["n_local_dos_domains"]][has_dos] <- unname(
                    dos_cnt[enriched[["nearest_anchor_uuid"]][has_dos]]
                )
            }
        }
    }

    canon_strict_rx <- stringr::regex(
        hmm_manifest[["canonical_maturase_strict_regex"]],
        ignore_case = TRUE
    )
    sag_p450_rx <- stringr::regex(
        hmm_manifest[["sagd_or_p450_anchor_regex"]],
        ignore_case = TRUE
    )
    all_maturases <- dom_features[["all_maturases"]]
    anc_dom <- sig_domtbl[
        sig_domtbl[["protein_uuid"]] %in% anchor_centers[["nearest_anchor_uuid"]],
        ,
        drop = FALSE
    ]

    enriched[["has_canonical_ripp_maturase"]] <- FALSE
    enriched[["has_only_ldn"]] <- FALSE
    if (nrow(anc_dom) > 0L) {
        anc_split <- split(anc_dom[["query_name"]], anc_dom[["protein_uuid"]])
        has_canon_vec <- vapply(
            anc_split,
            function(q_vec) {
                any(
                    ((q_vec %in% all_maturases) &
                        stringr::str_detect(q_vec, canon_strict_rx)) |
                        stringr::str_detect(q_vec, sag_p450_rx)
                )
            },
            logical(1L)
        )
        has_only_ldn_vec <- vapply(
            anc_split,
            function(q_vec) {
                any(q_vec == "Lant_dehydr_N") &&
                    !any(q_vec %in% c("LANC_like", "Lant_dehydr_C"))
            },
            logical(1L)
        )
        in_canon <- enriched[["nearest_anchor_uuid"]] %in% names(has_canon_vec)
        enriched[["has_canonical_ripp_maturase"]][in_canon] <- unname(
            has_canon_vec[enriched[["nearest_anchor_uuid"]][in_canon]]
        )
        enriched[["has_only_ldn"]][in_canon] <- unname(
            has_only_ldn_vec[enriched[["nearest_anchor_uuid"]][in_canon]]
        )
    }

    aa_vec <- enriched[["amino_acid_seq"]]
    seq_lens <- enriched[["seq_length"]]
    c_tail_20 <- stringr::str_sub(aa_vec, pmax(1L, seq_lens - 19L), seq_lens)
    c_tail_15 <- substr(aa_vec, pmax(1L, seq_lens - 14L), seq_lens)
    enriched[["c_tail_cst_frac"]] <- stringr::str_count(c_tail_20, "(?i)[CST]") /
        pmax(1L, nchar(c_tail_20))
    enriched[["c_tail_15_cst_frac"]] <- stringr::str_count(c_tail_15, "[CST]") /
        pmax(1L, nchar(c_tail_15))
    enriched[["wgk_c_term_motif"]] <- stringr::str_detect(
        aa_vec,
        "(?i)W[A-Z]{0,2}G[A-Z]{0,2}K[A-Z]{0,3}$"
    )
    enriched[["max_kd_18aa"]] <- compute_max_kd_18aa(aa_vec)
    enriched
}

compute_paralog_rescue_uuids <- function(
    scored_table,
    excluded_uuids,
    key_column = "candidate_uuid",
    require_min_length = FALSE
) {
    prio_mask <- (scored_table[["is_priority_hit"]] %in% TRUE) &
        !(scored_table[[key_column]] %in% excluded_uuids)
    if (require_min_length) {
        prio_mask <- prio_mask &
            !is.na(scored_table[["amino_acid_seq"]]) &
            (nchar(scored_table[["amino_acid_seq"]]) >= 20L)
    }
    if (!any(prio_mask)) {
        return(character())
    }

    anchors_prio <- scored_table[
        prio_mask,
        c(
            "genome_id", "seqnames", "candidate_uuid", "strand",
            "start", "seq_length", "amino_acid_seq"
        ),
        drop = FALSE
    ]
    colnames(anchors_prio) <- c(
        "genome_id", "seqnames", "prio_uuid", "prio_strand",
        "prio_start", "prio_len", "prio_aa"
    )

    cand_mask <- !(scored_table[["is_priority_hit"]] %in% TRUE) &
        !(scored_table[[key_column]] %in% excluded_uuids) &
        !(scored_table[["likely_signal_peptide"]] %in% TRUE) &
        ((scored_table[["prediction_source"]] == "prodigal") |
            ((scored_table[["prediction_source"]] == "six_frame_rescue") &
                (scored_table[["rbs_bonus"]] == 2L) &
                (scored_table[["composite_score"]] >= 3L)))
    if (!any(cand_mask)) {
        return(character())
    }

    cand_sub <- scored_table[
        cand_mask,
        c(
            key_column, "genome_id", "seqnames", "strand",
            "start", "seq_length", "amino_acid_seq"
        ),
        drop = FALSE
    ]
    colnames(cand_sub)[1L] <- "match_key"
    pair_tbl <- dplyr::inner_join(
        cand_sub,
        anchors_prio,
        by = c("genome_id", "seqnames"),
        relationship = "many-to-many"
    )
    pair_mask <- (pair_tbl[["strand"]] == pair_tbl[["prio_strand"]]) &
        (abs(pair_tbl[["start"]] - pair_tbl[["prio_start"]]) <= 5000L) &
        ((pmin(pair_tbl[["seq_length"]], pair_tbl[["prio_len"]]) /
            pmax(pair_tbl[["seq_length"]], pair_tbl[["prio_len"]])) >= 0.45)
    pair_tbl <- pair_tbl[pair_mask, , drop = FALSE]
    if (nrow(pair_tbl) == 0L) {
        return(character())
    }

    full_align <- pwalign::pairwiseAlignment(
        Biostrings::AAStringSet(pair_tbl[["amino_acid_seq"]]),
        Biostrings::AAStringSet(pair_tbl[["prio_aa"]]),
        type = "global"
    )
    full_id <- pwalign::nmatch(full_align) /
        pmax(nchar(pair_tbl[["amino_acid_seq"]]), nchar(pair_tbl[["prio_aa"]]))

    left_lead <- substr(
        pair_tbl[["amino_acid_seq"]], 1L,
        pmin(25L, nchar(pair_tbl[["amino_acid_seq"]]))
    )
    right_lead <- substr(
        pair_tbl[["prio_aa"]], 1L,
        pmin(25L, nchar(pair_tbl[["prio_aa"]]))
    )
    lead_align <- pwalign::pairwiseAlignment(
        Biostrings::AAStringSet(left_lead),
        Biostrings::AAStringSet(right_lead),
        type = "global"
    )
    lead_id <- pwalign::nmatch(lead_align) /
        pmax(nchar(left_lead), nchar(right_lead))

    unique(pair_tbl[["match_key"]][(full_id >= 0.35) | (lead_id >= 0.45)])
}

evaluate_base_calling_routes <- function(enriched_table, dom_features) {
    tbl <- add_same_strand_gg_paralog_identity(enriched_table)
    tandem_size <- tidyr::replace_na(tbl[["tandem_array_size"]], 1L)
    tbl[["tandem_array_size"]] <- tandem_size
    tbl[["tandem_bonus"]] <- ifelse(
        tandem_size >= 4L, 2L,
        ifelse(tandem_size >= 2L, 1L, 0L)
    )
    tbl[["local_graspetide_anchor"]] <-
        tbl[["nearest_anchor_uuid"]] %in% dom_features[["graspetide_anchors"]]

    prod_arrays <- unique(tbl[["tandem_array_id"]][
        !is.na(tbl[["tandem_array_id"]]) &
            (tbl[["prediction_source"]] != "six_frame_rescue")
    ])
    tbl[["tandem_has_prodigal"]] <- tbl[["tandem_array_id"]] %in% prod_arrays

    arr_support <- tbl[["near_2000"]]
    has_arr <- !is.na(tbl[["tandem_array_id"]])
    if (any(has_arr)) {
        arr_indices <- split(
            which(has_arr),
            tbl[["tandem_array_id"]][has_arr]
        )
        for (idx_vec in arr_indices) {
            span_bp <- max(tbl[["end"]][idx_vec], na.rm = TRUE) -
                min(tbl[["start"]][idx_vec], na.rm = TRUE) + 1L
            if (span_bp <= 15000L) {
                arr_support[idx_vec] <- any(
                    tbl[["distance_to_anchor_bp"]][idx_vec] <= 3500L,
                    na.rm = TRUE
                )
            }
        }
    }
    tbl[["array_anchor_support"]] <- arr_support

    newly_recog <- !(tbl[["evidence_precursor_hmm"]] %in% TRUE) &
        (tbl[["candidate_uuid"]] %in% dom_features[["promoted_leader_uuids"]]) &
        (tbl[["seq_length"]] <= 95L)
    tbl[["evidence_precursor_hmm"]] <-
        (tbl[["evidence_precursor_hmm"]] %in% TRUE) | newly_recog
    tbl[["architecture_score"]] <- tbl[["architecture_score"]] +
        3L * as.integer(newly_recog)

    len_gate <- ((tbl[["seq_length"]] >= 20L) & (tbl[["seq_length"]] <= 135L)) |
        (tbl[["anchor_role"]] %in% "fused_self_modifying_ripp") |
        ((tbl[["evidence_precursor_hmm"]] %in% TRUE) &
            (tbl[["seq_length"]] <= 150L))
    tbl <- tbl[len_gate, , drop = FALSE]
    if (nrow(tbl) == 0L) {
        return(list(tbl = tbl))
    }

    exempt_hydro <- (tbl[["anchor_role"]] == "accessory_c39_rre_seeded") &
        (tbl[["prediction_source"]] == "prodigal") &
        (tbl[["likely_hydrophobic_core"]] %in% TRUE) &
        !(tbl[["likely_signal_peptide"]] %in% TRUE) &
        (tbl[["architecture_score"]] >= 1L) &
        (tbl[["context_score"]] >= 2L) &
        (tbl[["rbs_bonus"]] >= 1L) &
        !is.na(tbl[["distance_to_anchor_bp"]]) &
        (tbl[["distance_to_anchor_bp"]] <= 800L) &
        (tbl[["seq_length"]] >= 50L) &
        (tbl[["seq_length"]] <= 95L)

    near_edge <- ((tbl[["strand"]] == "+") & (tbl[["start"]] <= 60L)) |
        ((tbl[["strand"]] == "-") &
            !is.na(tbl[["contig_length_bp"]]) &
            (tbl[["end"]] >= (tbl[["contig_length_bp"]] - 59L)))

    hydro_pen <- ifelse(
        (tbl[["evidence_precursor_hmm"]] %in% TRUE) | exempt_hydro,
        0L,
        (3L * as.integer(tbl[["likely_signal_peptide"]])) +
            (1L * as.integer(tbl[["likely_hydrophobic_core"]]))
    )
    score_base <- tbl[["composition_score"]] +
        tbl[["architecture_score"]] +
        tbl[["context_score"]] -
        hydro_pen -
        tbl[["rescue_penalty"]]
    score_tandem <- score_base + tbl[["tandem_bonus"]]
    comp_score <- score_tandem + tbl[["rbs_bonus"]]

    tbl[["exempt_hydrophobic_core"]] <- exempt_hydro
    tbl[["is_near_5prime_contig_edge"]] <- near_edge
    tbl[["hydrophobic_penalty"]] <- hydro_pen
    tbl[["total_score"]] <- score_base
    tbl[["score_base"]] <- score_base
    tbl[["score_tandem"]] <- score_tandem
    tbl[["composite_score"]] <- comp_score

    is_edge_sorf <- (tbl[["prediction_source"]] == "six_frame_rescue") &
        (tbl[["anchor_role"]] == "strict_maturase") &
        near_edge &
        !is.na(tbl[["distance_to_anchor_bp"]]) &
        (tbl[["distance_to_anchor_bp"]] > 0L) &
        (((tbl[["distance_to_anchor_bp"]] <= 150L) &
            (tbl[["architecture_score"]] >= 1L) &
            (comp_score >= 3L) &
            (tbl[["seq_length"]] >= 45L) &
            (tbl[["seq_length"]] <= 75L)) |
            ((tbl[["distance_to_anchor_bp"]] <= 800L) &
                (tbl[["composition_score"]] >= 2L) &
                (tbl[["rbs_bonus"]] == 2L) &
                (comp_score >= 4L) &
                (tbl[["seq_length"]] >= 35L) &
                (tbl[["seq_length"]] <= 65L)))

    is_ycao_ext <- (tbl[["prediction_source"]] == "prodigal") &
        (tbl[["anchor_is_ycao"]] %in% TRUE) &
        !is.na(tbl[["distance_to_anchor_bp"]]) &
        (tbl[["distance_to_anchor_bp"]] > 10000L) &
        (tbl[["distance_to_anchor_bp"]] <= 15000L) &
        ((tbl[["composition_score"]] + tbl[["architecture_score"]]) >= 2L) &
        (tbl[["rbs_bonus"]] == 2L) &
        (comp_score >= 5L)

    is_gg_paralog <- (tbl[["prediction_source"]] == "prodigal") &
        (tbl[["anchor_role"]] == "precursor_hmm_seeded") &
        !(tbl[["is_self_seeded"]] %in% TRUE) &
        !is.na(tbl[["distance_to_anchor_bp"]]) &
        (tbl[["distance_to_anchor_bp"]] <= 5000L) &
        (tbl[["has_double_glycine_motif"]] %in% TRUE) &
        (tbl[["rbs_bonus"]] == 2L) &
        !(tbl[["likely_signal_peptide"]] %in% TRUE) &
        (tbl[["same_strand_seed_full_id"]] >= 0.30)

    strong_prec_uuids <- dom_features[["strong_precursor_hmm_uuids"]]
    prec_seeded_ok <- (tbl[["evidence_precursor_hmm"]] %in% TRUE) &
        (tbl[["anchor_role"]] == "precursor_hmm_seeded") &
        (comp_score >= 3L) &
        (tbl[["candidate_uuid"]] %in% strong_prec_uuids)

    arch_comp_sum <- tbl[["composition_score"]] + tbl[["architecture_score"]]
    arch_gate <- ((arch_comp_sum >= 2L) |
        (tbl[["evidence_precursor_hmm"]] %in% TRUE)) &
        ((tbl[["prediction_source"]] != "six_frame_rescue") |
            (tbl[["architecture_score"]] >= 1L) |
            (tbl[["tandem_array_size"]] >= 2L) |
            is_edge_sorf)

    dist <- tbl[["distance_to_anchor_bp"]]
    is_prec <- tbl[["evidence_precursor_hmm"]] %in% TRUE
    prod_ctx <- (is_prec & (comp_score >= 4L) & (dist <= 10000L)) |
        (is_prec & (tbl[["anchor_role"]] == "strict_maturase") &
            (comp_score >= 3L) & (dist <= 2500L)) |
        prec_seeded_ok |
        ((comp_score >= 6L) & arch_gate &
            (tbl[["near_500"]] | tbl[["near_2000"]] |
                tbl[["is_fused_anchor"]])) |
        ((comp_score >= 5L) & arch_gate &
            tbl[["near_500"]] & (tbl[["rbs_bonus"]] >= 1L)) |
        ((comp_score >= 5L) & (arch_comp_sum >= 2L) &
            (tbl[["rbs_bonus"]] >= 1L) & !is.na(dist) & (dist <= 1000L)) |
        ((comp_score >= 5L) & (arch_comp_sum >= 2L) &
            (tbl[["rbs_bonus"]] == 2L) & (dist <= 5000L)) |
        (exempt_hydro & (tbl[["anchor_role"]] == "accessory_c39_rre_seeded") &
            (comp_score >= 4L)) |
        is_ycao_ext |
        is_gg_paralog

    sorf_ctx <- ((score_tandem >= 6L) & (tbl[["rbs_bonus"]] == 2L) &
        (arch_comp_sum >= 3L) & (dist > 0L) & tbl[["near_500"]]) | is_edge_sorf

    route_seq_ctx <- ifelse(
        tbl[["prediction_source"]] != "six_frame_rescue",
        prod_ctx,
        sorf_ctx
    ) %in% TRUE

    route_tandem <- (((comp_score >= 5L) &
        (arch_gate |
            ((tbl[["prediction_source"]] != "six_frame_rescue") &
                (tbl[["rbs_bonus"]] == 2L))) &
        (tbl[["tandem_array_size"]] >= 2L) &
        tbl[["array_anchor_support"]] &
        (((tbl[["prediction_source"]] != "six_frame_rescue") &
            (dist > 0L) & tbl[["tandem_has_prodigal"]] &
            (tbl[["rbs_bonus"]] >= 1L)) |
            ((dist > 0L) & tbl[["near_500"]] &
                (tbl[["composition_score"]] >= 2L) &
                (tbl[["rbs_bonus"]] == 2L) & (comp_score >= 7L)))) |
        ((tbl[["prediction_source"]] != "six_frame_rescue") &
            (tbl[["tandem_array_size"]] >= 2L) &
            tbl[["array_anchor_support"]] &
            tbl[["near_500"]] & (dist > 0L) & (comp_score >= 4L))) %in% TRUE

    route_operon <- (((tbl[["prediction_source"]] != "six_frame_rescue") &
        tbl[["near_500"]] &
        ((tbl[["local_graspetide_anchor"]] & (tbl[["rbs_bonus"]] == 2L)) |
            ((tbl[["anchor_role"]] %in%
                c("strict_maturase", "precursor_hmm_seeded")) &
                (dist <= 100L) & (tbl[["seq_length"]] <= 115L) &
                (comp_score >= 3L) &
                ((tbl[["rbs_bonus"]] >= 1L) | (arch_comp_sum >= 1L) |
                    (dist <= 10L))) |
            ((tbl[["anchor_role"]] == "strict_maturase") &
                (dist <= 250L) & (tbl[["seq_length"]] <= 100L) &
                (tbl[["rbs_bonus"]] == 2L) & (comp_score >= 4L)))) |
        is_edge_sorf) %in% TRUE

    sig_pep_exempt <- is_prec |
        ((tbl[["prediction_source"]] != "six_frame_rescue") &
            tbl[["near_500"]] & (tbl[["rbs_bonus"]] >= 2L) &
            (arch_comp_sum >= 2L))

    non_prec_uuids <- dom_features[["non_precursor_domain_uuids"]]
    base_priority <- (route_seq_ctx | route_tandem | route_operon) &
        (!(tbl[["likely_signal_peptide"]] %in% TRUE) | sig_pep_exempt) &
        !(tbl[["candidate_uuid"]] %in% non_prec_uuids)

    tbl <- dplyr::left_join(
        tbl,
        dom_features[["weak_cyano_tbl"]],
        by = "candidate_uuid"
    )
    weak_cyano <- tidyr::replace_na(tbl[["weak_band_cyanobactin_only"]], FALSE)
    tbl[["evidence_precursor_hmm_corroborated"]] <- is_prec &
        (!weak_cyano | (tbl[["has_cyanobactin_motif"]] %in% TRUE))

    has_strong_prec <- is_prec &
        (tbl[["candidate_uuid"]] %in% strong_prec_uuids)
    has_scaff_dom <- ((tbl[["n_local_nrps_pks_domains"]] >= 2L) |
        (tbl[["n_local_dos_domains"]] >= 2L)) &
        !(tbl[["has_canonical_ripp_maturase"]] %in% TRUE) &
        !has_strong_prec

    pass_nrps_pks <- !has_scaff_dom |
        (tbl[["same_strand_as_anchor"]] &
            (tbl[["rbs_bonus"]] == 2L) &
            (comp_score >= 7L) &
            !(tbl[["anchor_role"]] == "accessory_c39_rre_seeded"))
    pass_duf_veto <- !(tbl[["candidate_uuid"]] %in%
        dom_features[["excluded_duf_uuids"]])
    pass_ldn_gate <- !((tbl[["has_only_ldn"]] %in% TRUE) &
        (arch_comp_sum == 0L) &
        (tbl[["rbs_bonus"]] == 0L))

    tbl[["is_priority_hit"]] <- base_priority &
        pass_nrps_pks & pass_duf_veto & pass_ldn_gate

    list(
        tbl = tbl,
        base_priority = base_priority,
        route_seq_ctx = route_seq_ctx,
        route_tandem = route_tandem,
        route_operon = route_operon,
        pass_nrps_pks = pass_nrps_pks,
        pass_duf_veto = pass_duf_veto,
        pass_ldn_gate = pass_ldn_gate,
        has_strong_prec = has_strong_prec,
        arch_comp_sum = arch_comp_sum,
        is_prec = is_prec
    )
}

evaluate_conflict_and_targeted_rescues <- function(
    route_state,
    dom_features,
    strict_all_three_nulls_only
) {
    tbl <- route_state[["tbl"]]
    comp_score <- tbl[["composite_score"]]
    dist <- tbl[["distance_to_anchor_bp"]]
    non_prec_uuids <- dom_features[["non_precursor_domain_uuids"]]

    tbl[["contig_candidate_key"]] <- paste0(
        tbl[["seqnames"]], "::", tbl[["protein_id"]]
    )
    tbl[["contig_anchor_key"]] <- ifelse(
        is.na(tbl[["anchor_seqnames"]]),
        NA_character_,
        paste0(tbl[["anchor_seqnames"]], "::", tbl[["nearest_anchor_id"]])
    )
    tbl <- dplyr::left_join(
        tbl,
        dom_features[["maturase_cov_tbl"]],
        by = "contig_anchor_key"
    )
    mat_cov <- tbl[["canonical_maturase_max_cov"]]
    pass_trunc_cov <- !(((tbl[["n_local_nrps_pks_domains"]] >= 2L) |
        (tbl[["n_local_dos_domains"]] >= 2L)) &
        (tbl[["has_canonical_ripp_maturase"]] %in% TRUE) &
        !route_state[["has_strong_prec"]] &
        !is.na(mat_cov) & (mat_cov < 0.35) &
        !(tbl[["same_strand_as_anchor"]] &
            (tbl[["rbs_bonus"]] == 2L) &
            (comp_score >= 7L) &
            (tbl[["anchor_role"]] != "accessory_c39_rre_seeded")))

    pass_c39_gate <- !((tbl[["anchor_role"]] == "accessory_c39_rre_seeded") &
        !(tbl[["has_double_glycine_motif"]] %in% TRUE) &
        !route_state[["is_prec"]])

    pass_all_conflict <- route_state[["pass_nrps_pks"]] &
        route_state[["pass_duf_veto"]] &
        route_state[["pass_ldn_gate"]] &
        pass_trunc_cov &
        pass_c39_gate

    paralog_pass1 <- compute_paralog_rescue_uuids(
        tbl,
        excluded_uuids = non_prec_uuids,
        key_column = "candidate_uuid",
        require_min_length = FALSE
    )
    route_paralog <- !(tbl[["is_priority_hit"]] %in% TRUE) &
        (tbl[["candidate_uuid"]] %in% paralog_pass1)
    effective_base <- (tbl[["is_priority_hit"]] | route_paralog) &
        pass_trunc_cov & pass_c39_gate

    cand_contig_keys <- tbl[["contig_candidate_key"]]
    anc_contig_keys <- tbl[["contig_anchor_key"]]

    route_wgk <- (tbl[["prediction_source"]] == "six_frame_rescue") &
        (comp_score >= 5L) &
        (tbl[["anchor_role"]] == "strict_maturase") &
        tbl[["same_strand_as_anchor"]] &
        tbl[["is_upstream_of_anchor"]] &
        !is.na(dist) & (dist <= 200L) &
        (tbl[["rbs_score"]] >= 0.70) &
        !(tbl[["likely_signal_peptide"]] %in% TRUE) &
        (tbl[["seq_length"]] <= 35L) &
        (anc_contig_keys %in% dom_features[["wgk_anchor_uuids"]]) &
        (tbl[["wgk_c_term_motif"]] %in% TRUE) &
        !(cand_contig_keys %in% non_prec_uuids) &
        pass_all_conflict

    route_sagd <- (anc_contig_keys %in% dom_features[["sagd_anchor_uuids"]]) &
        (tbl[["c_tail_15_cst_frac"]] >= 0.45) &
        (tbl[["rbs_score"]] >= 0.85) &
        (tbl[["composition_score"]] >= 2L) &
        (tbl[["seq_length"]] <= 50L) &
        !is.na(dist) & (dist <= 3500L) &
        !(tbl[["likely_signal_peptide"]] %in% TRUE) &
        !(cand_contig_keys %in% non_prec_uuids) &
        pass_all_conflict

    route_mbnc <- (anc_contig_keys %in% dom_features[["mbnc_anchor_uuids"]]) &
        tbl[["same_strand_as_anchor"]] &
        tbl[["is_upstream_of_anchor"]] &
        (tbl[["rbs_score"]] >= 0.85) &
        (tbl[["architecture_score"]] >= 2L) &
        (tbl[["count_cysteine"]] >= 1L) &
        !is.na(dist) & (dist <= 2000L) &
        !(tbl[["likely_signal_peptide"]] %in% TRUE) &
        !(cand_contig_keys %in% non_prec_uuids) &
        pass_all_conflict

    route_compact_cys <- (tbl[["prediction_source"]] == "prodigal") &
        (comp_score >= 5L) &
        (tbl[["anchor_role"]] == "strict_maturase") &
        (tbl[["has_canonical_ripp_maturase"]] %in% TRUE) &
        tbl[["same_strand_as_anchor"]] &
        tbl[["is_upstream_of_anchor"]] &
        !is.na(dist) & (dist <= 400L) &
        (tbl[["composition_score"]] >= 2L) &
        (tbl[["count_cysteine"]] >= 2L) &
        !(tbl[["likely_signal_peptide"]] %in% TRUE) &
        !(cand_contig_keys %in% non_prec_uuids) &
        pass_all_conflict

    tbl[["is_priority_hit"]] <- effective_base | route_wgk | route_sagd |
        route_mbnc | route_compact_cys

    paralog_pass2 <- compute_paralog_rescue_uuids(
        tbl,
        excluded_uuids = non_prec_uuids,
        key_column = "contig_candidate_key",
        require_min_length = TRUE
    )
    add_paralog2 <- !(tbl[["is_priority_hit"]] %in% TRUE) &
        (cand_contig_keys %in% paralog_pass2) &
        pass_all_conflict
    route_paralog <- route_paralog | add_paralog2
    tbl[["is_priority_hit"]] <- tbl[["is_priority_hit"]] | add_paralog2

    base_prio <- route_state[["base_priority"]]
    other_routes_true <- (route_state[["route_seq_ctx"]] & base_prio &
        pass_trunc_cov & pass_c39_gate) |
        (route_state[["route_tandem"]] & base_prio &
            pass_trunc_cov & pass_c39_gate) |
        (route_state[["route_operon"]] & base_prio &
            pass_trunc_cov & pass_c39_gate) |
        (route_paralog & pass_trunc_cov & pass_c39_gate) |
        route_wgk | route_mbnc | route_compact_cys
    unique_sagd_rescue <- route_sagd & !other_routes_true

    if (strict_all_three_nulls_only) {
        tbl[["is_priority_hit"]] <- tbl[["is_priority_hit"]] & !unique_sagd_rescue
    }

    route_state[["tbl"]] <- tbl
    route_state[["pass_trunc_cov"]] <- pass_trunc_cov
    route_state[["pass_c39_gate"]] <- pass_c39_gate
    route_state[["pass_all_conflict"]] <- pass_all_conflict
    route_state[["route_paralog"]] <- route_paralog
    route_state[["route_wgk"]] <- route_wgk
    route_state[["route_sagd"]] <- route_sagd
    route_state[["route_mbnc"]] <- route_mbnc
    route_state[["route_compact_cys"]] <- route_compact_cys
    route_state[["unique_sagd_rescue"]] <- unique_sagd_rescue
    route_state
}

classify_exploratory_categories <- function(
    tbl,
    is_prio,
    is_exploratory,
    arch_comp_sum,
    prec_hmm_class
) {
    exp_category <- rep(NA_character_, nrow(tbl))
    if (!any(is_exploratory)) {
        return(exp_category)
    }

    core_rows <- tbl[is_prio, , drop = FALSE]
    overlaps_core <- rep(FALSE, sum(is_exploratory))
    if (nrow(core_rows) > 0L) {
        exp_rows <- tbl[is_exploratory, , drop = FALSE]
        core_seqnames <- paste(
            core_rows[["genome_id"]],
            core_rows[["seqnames"]],
            sep = "::"
        )
        exp_seqnames <- paste(
            exp_rows[["genome_id"]],
            exp_rows[["seqnames"]],
            sep = "::"
        )
        shared_levels <- unique(c(core_seqnames, exp_seqnames))
        core_gr <- GenomicRanges::GRanges(
            factor(core_seqnames, levels = shared_levels),
            IRanges::IRanges(core_rows[["start"]], core_rows[["end"]]),
            strand = core_rows[["strand"]]
        )
        exp_gr <- GenomicRanges::GRanges(
            factor(exp_seqnames, levels = shared_levels),
            IRanges::IRanges(exp_rows[["start"]], exp_rows[["end"]]),
            strand = exp_rows[["strand"]]
        )
        ov_hits <- GenomicRanges::findOverlaps(
            exp_gr, core_gr,
            minoverlap = 15L,
            ignore.strand = FALSE
        )
        if (length(ov_hits) > 0L) {
            overlaps_core[unique(S4Vectors::queryHits(ov_hits))] <- TRUE
        }
    }

    exp_arch_sum <- arch_comp_sum[is_exploratory]
    exp_rbs <- tbl[["rbs_bonus"]][is_exploratory]
    exp_hmm <- prec_hmm_class[is_exploratory]
    exp_category[is_exploratory] <- ifelse(
        exp_hmm != "none", "precursor_hmm_unpromoted",
        ifelse(
            overlaps_core, "alternative_start_candidate",
            ifelse(
                (exp_arch_sum >= 2L) & (exp_rbs >= 1L),
                "composition_and_rbs",
                ifelse(
                    (exp_arch_sum >= 2L) & (exp_rbs == 0L),
                    "composition_only",
                    ifelse(
                        (exp_arch_sum < 2L) & (exp_rbs >= 1L),
                        "rbs_context_only",
                        "anchor_context_only"
                    )
                )
            )
        )
    )
    exp_category
}

annotate_candidate_provenance_columns <- function(rule_state, dom_features) {
    tbl <- rule_state[["tbl"]]
    comp_score <- tbl[["composite_score"]]
    dist <- tbl[["distance_to_anchor_bp"]]
    non_prec_uuids <- dom_features[["non_precursor_domain_uuids"]]
    strong_prec_uuids <- dom_features[["strong_precursor_hmm_uuids"]]
    cand_contig_keys <- tbl[["contig_candidate_key"]]

    is_prio <- tbl[["is_priority_hit"]] %in% TRUE
    is_exploratory <- !is_prio &
        rule_state[["pass_all_conflict"]] &
        !(cand_contig_keys %in% non_prec_uuids) &
        !(tbl[["likely_signal_peptide"]] %in% TRUE) &
        !is.na(dist) & (dist <= 2000L) &
        ((comp_score >= 3L) | (tbl[["rbs_bonus"]] >= 1L))

    prec_hmm_class <- ifelse(
        cand_contig_keys %in% strong_prec_uuids, "strong_e1e10",
        ifelse(rule_state[["is_prec"]], "standard_e1e5", "none")
    )
    cleavage_raw <- paste0(
        ifelse(tbl[["has_double_glycine_motif"]] %in% TRUE, "GG;", ""),
        ifelse(tbl[["has_lanthipeptide_composition"]] %in% TRUE, "Lanthi;", ""),
        ifelse(tbl[["has_sactipeptide_composition"]] %in% TRUE, "Sacti;", ""),
        ifelse(tbl[["has_cyanobactin_motif"]] %in% TRUE, "Cyanobactin;", ""),
        ifelse(tbl[["wgk_c_term_motif"]] %in% TRUE, "WgK;", "")
    )
    cleavage_clean <- stringr::str_remove(cleavage_raw, ";$")
    cleavage_clean <- ifelse(nzchar(cleavage_clean), cleavage_clean, "none")

    comp_flag <- ifelse(
        cand_contig_keys %in% non_prec_uuids,
        "vetoed_non_precursor_domain",
        ifelse(
            !rule_state[["pass_trunc_cov"]], "vetoed_truncated_nrps_pks_maturase",
            ifelse(
                !rule_state[["pass_c39_gate"]], "vetoed_uncorroborated_c39_abc",
                ifelse(
                    (tbl[["n_local_nrps_pks_domains"]] >= 2L) |
                        (tbl[["n_local_dos_domains"]] >= 2L),
                    "nrps_pks_2dos_neighborhood",
                    "clean"
                )
            )
        )
    )

    tbl[["confidence_category"]] <- ifelse(
        is_prio, "high_confidence_core",
        ifelse(is_exploratory, "exploratory_hypothesis", "rejected")
    )
    tbl[["is_high_confidence"]] <- is_prio
    tbl[["statistical_validation_status"]] <- ifelse(
        is_prio,
        ifelse(
            rule_state[["unique_sagd_rescue"]],
            "composition_conditioned_context_rescue",
            "validated_all_three_nulls"
        ),
        NA_character_
    )
    tbl[["passes_specificity_conflict_filters"]] <- rule_state[["pass_all_conflict"]]
    tbl[["evidence_sequence_context_route"]] <- rule_state[["route_seq_ctx"]]
    tbl[["evidence_tandem_array_route"]] <- rule_state[["route_tandem"]]
    tbl[["evidence_operon_coupled_route"]] <- rule_state[["route_operon"]]
    tbl[["evidence_paralog_rescue"]] <- rule_state[["route_paralog"]]
    tbl[["evidence_wgk_rsam_six_frame_rescue"]] <- rule_state[["route_wgk"]]
    tbl[["evidence_sagd_poly_cst_ctail_rescue"]] <- rule_state[["route_sagd"]]
    tbl[["evidence_mbnc_methanobactin_rescue"]] <- rule_state[["route_mbnc"]]
    tbl[["evidence_compact_cys_rich_prodigal_rescue"]] <- rule_state[["route_compact_cys"]]
    tbl[["evidence_yknx_efflux_adaptor_route"]] <- rep(FALSE, nrow(tbl))
    tbl[["evidence_precursor_hmm_class"]] <- prec_hmm_class
    tbl[["evidence_leader_core_arch"]] <- ifelse(
        (prec_hmm_class != "none") & (tbl[["architecture_score"]] >= 3L),
        "curated_hmm_plus_motif",
        ifelse(
            (tbl[["architecture_score"]] >= 2L) &
                (tbl[["composition_score"]] >= 2L),
            "high_comp_and_arch",
            ifelse(
                rule_state[["arch_comp_sum"]] >= 2L,
                "moderate_comp_or_arch",
                "minimal_or_none"
            )
        )
    )
    tbl[["evidence_cleavage_motif"]] <- cleavage_clean
    tbl[["evidence_paralog_or_tandem_support"]] <- ifelse(
        rule_state[["route_paralog"]], "paralog_rescue",
        ifelse(
            (tbl[["tandem_array_size"]] >= 2L) &
                (tbl[["array_anchor_support"]] %in% TRUE),
            paste0("tandem_size_", tbl[["tandem_array_size"]]),
            "singleton"
        )
    )
    tbl[["evidence_anchor_context"]] <- paste0(
        tbl[["anchor_role"]], "|",
        ifelse(tbl[["same_strand_as_anchor"]] %in% TRUE, "same_strand", "opp_strand"),
        "|", tidyr::replace_na(as.character(dist), "NA"), "bp"
    )
    tbl[["evidence_rbs_strength_class"]] <- ifelse(
        tbl[["rbs_bonus"]] == 2L, "strong_sd_rbs2",
        ifelse(tbl[["rbs_bonus"]] == 1L, "moderate_sd_rbs1", "weak_or_absent_rbs0")
    )
    tbl[["evidence_genomic_integrity"]] <- ifelse(
        tbl[["is_near_5prime_contig_edge"]] %in% TRUE,
        "5prime_edge_truncated",
        "complete"
    )
    tbl[["evidence_competing_domain_flag"]] <- comp_flag
    tbl[["exploratory_evidence_category"]] <- classify_exploratory_categories(
        tbl = tbl,
        is_prio = is_prio,
        is_exploratory = is_exploratory,
        arch_comp_sum = rule_state[["arch_comp_sum"]],
        prec_hmm_class = prec_hmm_class
    )

    hash_inputs <- paste(
        tbl[["genome_id"]],
        tbl[["seqnames"]],
        tbl[["strand"]],
        tbl[["start"]],
        tbl[["end"]],
        tbl[["amino_acid_seq"]],
        sep = "|"
    )
    tbl[["candidate_sha256_id"]] <- as.character(openssl::sha256(hash_inputs))
    tbl[["contig_candidate_key"]] <- NULL
    tbl[["contig_anchor_key"]] <- NULL
    tbl
}

apply_core_precursor_rules <- function(
    enriched_table,
    dom_features,
    strict_all_three_nulls_only = FALSE
) {
    route_state <- evaluate_base_calling_routes(enriched_table, dom_features)
    if (nrow(route_state[["tbl"]]) == 0L) {
        return(route_state[["tbl"]])
    }
    rule_state <- evaluate_conflict_and_targeted_rescues(
        route_state = route_state,
        dom_features = dom_features,
        strict_all_three_nulls_only = strict_all_three_nulls_only
    )
    annotate_candidate_provenance_columns(rule_state, dom_features)
}

#' Score and Call Core RiPP Precursor Candidates
#'
#' Evaluates Stage-1 candidate ORFs across composition, leader/cleavage
#' architecture, genomic proximity, Shine-Dalgarno RBS support, hydropathy and
#' non-precursor domain vetoes, NRPS/PKS conflict filters, paralog rescue, and
#' targeted WgK/SagD/MbnC/compact-cysteine rescues.
#'
#' @param candidate_table Tibble returned by
#'     \code{\link{extract_anchored_candidates}}.
#' @param loaded_inputs List returned by \code{\link{load_genome_inputs}}.
#' @param hmm_manifest List returned by \code{\link{load_default_hmm_manifest}}.
#' @param strict_all_three_nulls_only Logical; when \code{TRUE}, demotes
#'     composition-conditioned SagD C-tail rescues from
#'     \code{"high_confidence_core"} to \code{"exploratory_hypothesis"} or
#'     \code{"rejected"} (default \code{FALSE}).
#'
#' @return A \code{\link[tibble]{tibble}} of scored candidates with confidence
#'     classification, provenance booleans, and deterministic
#'     \code{candidate_sha256_id}.
#' @examples
#' example_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
#' sample_sheet <- build_sample_sheet(
#'     fasta_dir = file.path(example_root, "fasta"),
#'     gff_dir = file.path(example_root, "gff"),
#'     faa_dir = file.path(example_root, "faa"),
#'     domtblout_dir = file.path(example_root, "domtblout")
#' )
#' loaded_inputs <- load_genome_inputs(sample_sheet)
#' hmm_manifest <- load_default_hmm_manifest()
#' raw_cands <- extract_anchored_candidates(loaded_inputs, hmm_manifest)
#' scored <- call_precursors(raw_cands, loaded_inputs, hmm_manifest)
#' table(scored$confidence_category)
#' @export
call_precursors <- function(
    candidate_table,
    loaded_inputs,
    hmm_manifest = load_default_hmm_manifest(),
    strict_all_three_nulls_only = FALSE
) {
    if (nrow(candidate_table) == 0L) {
        return(tibble::tibble())
    }
    dom_features <- compute_domtbl_feature_sets(
        domtbl_table = loaded_inputs[["domtbl"]],
        candidate_uuids = candidate_table[["candidate_uuid"]],
        hmm_manifest = hmm_manifest
    )
    enriched <- enrich_scaffold_and_anchor_context(
        candidate_table = candidate_table,
        loaded_inputs = loaded_inputs,
        dom_features = dom_features,
        hmm_manifest = hmm_manifest
    )
    apply_core_precursor_rules(
        enriched_table = enriched,
        dom_features = dom_features,
        strict_all_three_nulls_only = strict_all_three_nulls_only
    )
}
