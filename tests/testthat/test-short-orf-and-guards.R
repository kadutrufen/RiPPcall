test_that("automatic P450 short-ORF scanner fires only when triggered", {
    motif_calls <- as.data.frame(
        toy_ripp_locus,
        slot_name = "short_orf_motif_calls"
    )
    expect_equal(nrow(motif_calls), 1L)
    expect_equal(motif_calls$genome_id, "BGC0002099")
    expect_equal(motif_calls$amino_acid_seq, "MRYFH")
    expect_equal(
        motif_calls$statistical_validation_status,
        "validated_all_three_nulls"
    )
    expect_false("BGC0001201" %in% motif_calls$genome_id)

    p450_only_sheet <- toy_sample_sheet[
        toy_sample_sheet$genome_id == "BGC0002099",
        ,
        drop = FALSE
    ]
    disabled_res <- call_ripp_loci(
        p450_only_sheet,
        run_short_orf_motif_scanners = FALSE
    )
    expect_equal(length(short_orf_motif_calls(disabled_res)), 0L)

    absent_inputs <- list(
        per_genome = toy_loaded_inputs$per_genome["BGC0001201"],
        domtbl = toy_loaded_inputs$domtbl[
            toy_loaded_inputs$domtbl$genome_id == "BGC0001201",
            ,
            drop = FALSE
        ]
    )
    absent_hits <- scan_anchor_triggered_short_orfs(
        absent_inputs,
        toy_hmm_manifest
    )
    expect_equal(nrow(absent_hits), 0L)
})

test_that("coordination 5-kb span cap and opposite-strand guard suppress FPs", {
    distant_pair <- tibble::tibble(
        candidate_uuid = c("g1::p1", "g1::p2"),
        genome_id = c("g1", "g1"),
        seqnames = c("ctg1", "ctg1"),
        start = c(100L, 12000L),
        end = c(250L, 12150L),
        strand = c("+", "+"),
        amino_acid_seq = c(
            "MTQKEQLLKQLQEKAGSLQGLAGGSTTTTTCCCC",
            "MTQKEQLLKQLQEKAGSLQGLAGGSTTTTTCCCC"
        ),
        seq_length = c(34L, 34L),
        nearest_anchor_id = c("ctg1_5", "ctg1_15"),
        distance_to_anchor_bp = c(6000L, 6000L),
        composition_score = c(2L, 2L),
        architecture_score = c(1L, 1L),
        evidence_precursor_hmm = c(FALSE, FALSE),
        evidence_precursor_hmm_corroborated = c(FALSE, FALSE),
        tandem_array_size = c(1L, 1L)
    )
    eval_capped <- RiPPcall:::evaluate_single_locus_coordination(
        locus_core_orfs = distant_pair,
        superfamily_map = list(),
        region_fallback_max_span_bp = 5000L,
        require_opp_strand_hmm_compat = TRUE
    )
    expect_false(eval_capped$is_coordinated_multi_precursor)

    opp_pair <- tibble::tibble(
        candidate_uuid = c("g2::p1", "g2::p2"),
        genome_id = c("g2", "g2"),
        seqnames = c("ctg1", "ctg1"),
        start = c(100L, 2000L),
        end = c(250L, 2150L),
        strand = c("+", "-"),
        amino_acid_seq = c(
            "MKQIEGKLSAIVLAALLAASTTTCCCGGGVVVV",
            "MRSTDFHLPWQEYCNKMVASDERFGHTYUIOP"
        ),
        seq_length = c(33L, 32L),
        nearest_anchor_id = c("ctg1_3", "ctg1_3"),
        distance_to_anchor_bp = c(500L, 500L),
        composition_score = c(2L, 2L),
        architecture_score = c(3L, 3L),
        evidence_precursor_hmm = c(TRUE, TRUE),
        evidence_precursor_hmm_corroborated = c(TRUE, TRUE),
        tandem_array_size = c(1L, 1L)
    )
    mismatch_map <- list(
        `g2::p1` = "aip_quorum",
        `g2::p2` = "circular_or_leaderless_bacteriocin"
    )
    match_map <- list(
        `g2::p1` = "lanthipeptide",
        `g2::p2` = "lanthipeptide"
    )

    eval_mismatch <- RiPPcall:::evaluate_single_locus_coordination(
        locus_core_orfs = opp_pair,
        superfamily_map = mismatch_map,
        region_fallback_max_span_bp = 5000L,
        require_opp_strand_hmm_compat = TRUE
    )
    expect_false(eval_mismatch$is_coordinated_multi_precursor)

    eval_match <- RiPPcall:::evaluate_single_locus_coordination(
        locus_core_orfs = opp_pair,
        superfamily_map = match_map,
        region_fallback_max_span_bp = 5000L,
        require_opp_strand_hmm_compat = TRUE
    )
    expect_true(eval_match$is_coordinated_multi_precursor)
})
