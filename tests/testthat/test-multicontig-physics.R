build_synthetic_coding_dna <- function(aa_seq) {
    codon_map <- c(
        A = "GCC", C = "TGC", D = "GAC", E = "GAG", F = "TTC",
        G = "GGC", H = "CAC", I = "ATC", K = "AAG", L = "CTG",
        M = "ATG", N = "AAC", P = "CCC", Q = "CAG", R = "CGC",
        S = "TCC", T = "ACC", V = "GTC", W = "TGG", Y = "TAC"
    )
    aa_chars <- strsplit(aa_seq, "")[[1L]]
    paste0(paste(unname(codon_map[aa_chars]), collapse = ""), "TAA")
}

plant_orf_into_contig <- function(
    contig_chars,
    orf_start,
    aa_seq,
    strand_sign
) {
    rbs_prefix <- "AAAAGGAGGAAATTT"
    coding_dna <- build_synthetic_coding_dna(aa_seq)
    coding_len <- nchar(coding_dna)
    orf_end <- orf_start + coding_len - 1L
    if (strand_sign == "+") {
        full_block <- paste0(rbs_prefix, coding_dna)
        block_chars <- strsplit(full_block, "")[[1L]]
        idx_start <- orf_start - nchar(rbs_prefix)
        contig_chars[seq.int(idx_start, orf_end)] <- block_chars
    } else {
        fwd_block <- paste0(rbs_prefix, coding_dna)
        rc_block <- as.character(
            Biostrings::reverseComplement(Biostrings::DNAString(fwd_block))
        )
        block_chars <- strsplit(rc_block, "")[[1L]]
        idx_end <- orf_end + nchar(rbs_prefix)
        contig_chars[seq.int(orf_start, idx_end)] <- block_chars
    }
    list(chars = contig_chars, start = orf_start, end = orf_end)
}

format_domtbl_row <- function(
    target_name,
    tlen,
    query_name,
    query_acc,
    qlen,
    evalue,
    hmm_from,
    hmm_to
) {
    paste(
        target_name, "-", as.integer(tlen), query_name, query_acc,
        as.integer(qlen), format(evalue, scientific = TRUE), "100.0", "0.0",
        "1", "1", format(evalue, scientific = TRUE),
        format(evalue, scientific = TRUE), "100.0", "0.0",
        as.integer(hmm_from), as.integer(hmm_to), "1", as.integer(tlen),
        "1", as.integer(tlen), "0.95", "-"
    )
}

test_that("multi-contig lookup keys enforce V11 rules across contigs", {
    work_dir <- tempfile("rippcall_multicontig_")
    on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)
    fa_dir <- file.path(work_dir, "fasta")
    gff_dir <- file.path(work_dir, "gff")
    faa_dir <- file.path(work_dir, "faa")
    dom_dir <- file.path(work_dir, "domtblout")
    dir.create(fa_dir, recursive = TRUE)
    dir.create(gff_dir, recursive = TRUE)
    dir.create(faa_dir, recursive = TRUE)
    dir.create(dom_dir, recursive = TRUE)

    genome_id <- "TEST_GENOME_01"
    contig_1_seq <- paste(rep("C", 3000L), collapse = "")
    contig_chars <- rep("C", 210000L)

    anchor_aa <- paste(rep("MKKKK", 90L), collapse = "")
    pqqd_aa <- "MKKKKKKKKKDLKKLGGSTCSTCSTCSSCCSSST"
    prec_weak_aa <- paste0(
        "MEEEEKKKKKDLKKLGG",
        paste(rep("K", 43L), collapse = "")
    )
    sagd_sorf_aa <- "MEEEKRRQEEKRRQECSTCSTCSTCSTCST"
    wgk_sorf_aa <- "MEKSTCSTKKCSTCSTKSWGKK"
    mbnc_sorf_aa <- "MEEEKRRRRRRGGKEAAAACPPKKRRRR"
    strong_prec_aa <- "MEEEKRRRRRRDLKKLGGKKCSTCSTKKCSTKK"

    planted_specs <- list(
        list(
            id = "7_1", pid = "contig_7_1", start = 4700L,
            aa = pqqd_aa, strand_sign = "+", gff = TRUE
        ),
        list(
            id = "7_2", pid = "contig_7_2", start = 5000L,
            aa = anchor_aa, strand_sign = "+", gff = TRUE
        ),
        list(
            id = "7_3", pid = "contig_7_3", start = 35000L,
            aa = anchor_aa, strand_sign = "+", gff = TRUE
        ),
        list(
            id = "7_4", pid = "contig_7_4", start = 37000L,
            aa = anchor_aa, strand_sign = "+", gff = TRUE
        ),
        list(
            id = "7_5", pid = "contig_7_5", start = 40000L,
            aa = anchor_aa, strand_sign = "+", gff = TRUE
        ),
        list(
            id = "7_6", pid = "contig_7_6", start = 42500L,
            aa = prec_weak_aa, strand_sign = "-", gff = TRUE
        ),
        list(
            id = "7_7", pid = "contig_7_7", start = 75000L,
            aa = anchor_aa, strand_sign = "+", gff = TRUE
        ),
        list(
            id = "7_sagd", pid = NULL, start = 77000L,
            aa = sagd_sorf_aa, strand_sign = "-", gff = FALSE
        ),
        list(
            id = "7_8", pid = "contig_7_8", start = 110000L,
            aa = anchor_aa, strand_sign = "+", gff = TRUE
        ),
        list(
            id = "7_wgk", pid = NULL, start = 109820L,
            aa = wgk_sorf_aa, strand_sign = "+", gff = FALSE
        ),
        list(
            id = "7_9", pid = "contig_7_9", start = 145000L,
            aa = anchor_aa, strand_sign = "+", gff = TRUE
        ),
        list(
            id = "7_mbnc", pid = NULL, start = 144000L,
            aa = mbnc_sorf_aa, strand_sign = "+", gff = FALSE
        ),
        list(
            id = "7_10", pid = "contig_7_10", start = 179700L,
            aa = strong_prec_aa, strand_sign = "+", gff = TRUE
        ),
        list(
            id = "7_11", pid = "contig_7_11", start = 180000L,
            aa = anchor_aa, strand_sign = "+", gff = TRUE
        )
    )

    gff_lines <- "##gff-version 3"
    faa_lines <- character()
    coord_map <- list()

    for (spec in planted_specs) {
        planted <- plant_orf_into_contig(
            contig_chars, spec$start, spec$aa, spec$strand_sign
        )
        contig_chars <- planted$chars
        coord_map[[spec$id]] <- planted
        if (spec$gff) {
            gff_lines <- c(
                gff_lines,
                paste(
                    "contig_7", "Prodigal", "CDS", planted$start, planted$end,
                    "100.0", spec$strand_sign, "0",
                    paste0("ID=", spec$id, ";partial=00;start_type=ATG;"),
                    sep = "\t"
                )
            )
            faa_lines <- c(faa_lines, paste0(">", spec$pid), spec$aa)
        }
    }

    contig_7_seq <- paste(contig_chars, collapse = "")
    writeLines(
        c(">contig_1", contig_1_seq, ">contig_7", contig_7_seq),
        file.path(fa_dir, paste0(genome_id, ".fa"))
    )
    writeLines(gff_lines, file.path(gff_dir, paste0(genome_id, ".gff")))
    writeLines(faa_lines, file.path(faa_dir, paste0(genome_id, ".faa")))

    dom_lines <- c(
        format_domtbl_row(
            "contig_7_2", 450L, "Lant_dehydr_N", "PF04738.1",
            310L, 1e-45, 1L, 300L
        ),
        format_domtbl_row(
            "contig_7_2", 450L, "LANC_like", "PF05147.1",
            310L, 1e-45, 1L, 300L
        ),
        format_domtbl_row(
            "contig_7_1", nchar(pqqd_aa), "PqqD", "PF05402.1",
            80L, 1e-20, 1L, 76L
        ),
        format_domtbl_row(
            "contig_7_3", 450L, "AMP-binding", "PF00501.1",
            400L, 1e-45, 1L, 380L
        ),
        format_domtbl_row(
            "contig_7_4", 450L, "Condensation", "PF00668.1",
            400L, 1e-45, 1L, 380L
        ),
        format_domtbl_row(
            "contig_7_5", 450L, "PGAP_geopep_mat_rSAM", "NF040001.1",
            350L, 1e-12, 1L, 80L
        ),
        format_domtbl_row(
            "contig_7_6", nchar(prec_weak_aa), "TIGR03731", "TIGR03731.1",
            60L, 1e-07, 1L, 58L
        ),
        format_domtbl_row(
            "contig_7_7", 450L, "YcaO", "PF02624.1",
            320L, 1e-60, 1L, 305L
        ),
        format_domtbl_row(
            "contig_7_7", 450L, "PGAP_TOMM_cyclo_SagD", "TIGR03604.1",
            370L, 1e-60, 1L, 355L
        ),
        format_domtbl_row(
            "contig_7_8", 450L, "PGAP_rSAM_ocin_1", "NF033001.1",
            350L, 1e-50, 1L, 335L
        ),
        format_domtbl_row(
            "contig_7_8", 450L, "PGAP_rSAM_WgK_link", "NF050035.1",
            360L, 1e-50, 1L, 345L
        ),
        format_domtbl_row(
            "contig_7_9", 450L, "PGAP_methbact_MbnC", "TIGR04160.2",
            180L, 1e-60, 1L, 175L
        ),
        format_domtbl_row(
            "contig_7_10", nchar(strong_prec_aa), "TIGR03731", "TIGR03731.1",
            60L, 1e-18, 1L, 58L
        ),
        format_domtbl_row(
            "contig_7_11", 450L, "LANC_like", "PF05147.1",
            310L, 1e-50, 1L, 300L
        )
    )
    writeLines(
        dom_lines,
        file.path(dom_dir, paste0(genome_id, "_domtblout.txt"))
    )

    sheet <- build_sample_sheet(fa_dir, gff_dir, faa_dir, dom_dir)
    locus <- call_ripp_loci(sheet, run_short_orf_motif_scanners = TRUE)
    cand_tbl <- as.data.frame(locus, slot_name = "all_candidates")

    expect_true(all(cand_tbl[["genome_id"]] == genome_id))
    expect_true(all(cand_tbl[["seqnames"]] == "contig_7"))

    pqqd_row <- cand_tbl[
        cand_tbl[["protein_id"]] == "contig_7_1", , drop = FALSE
    ]
    expect_equal(nrow(pqqd_row), 1L)
    expect_false(pqqd_row[["is_high_confidence"]])
    expect_equal(pqqd_row[["confidence_category"]], "rejected")
    expect_equal(
        pqqd_row[["evidence_competing_domain_flag"]],
        "vetoed_non_precursor_domain"
    )

    trunc_row <- cand_tbl[
        cand_tbl[["protein_id"]] == "contig_7_6", , drop = FALSE
    ]
    expect_equal(nrow(trunc_row), 1L)
    expect_lt(trunc_row[["canonical_maturase_max_cov"]], 0.35)
    expect_false(trunc_row[["passes_specificity_conflict_filters"]])
    expect_false(trunc_row[["is_high_confidence"]])
    expect_equal(
        trunc_row[["evidence_competing_domain_flag"]],
        "vetoed_truncated_nrps_pks_maturase"
    )

    sagd_id <- paste0(
        "contig_7_sORF_", coord_map[["7_sagd"]]$start, "_",
        coord_map[["7_sagd"]]$end, "_minus"
    )
    sagd_row <- cand_tbl[cand_tbl[["protein_id"]] == sagd_id, , drop = FALSE]
    expect_equal(nrow(sagd_row), 1L)
    expect_true(sagd_row[["is_high_confidence"]])
    expect_true(sagd_row[["evidence_sagd_poly_cst_ctail_rescue"]])
    expect_equal(
        sagd_row[["statistical_validation_status"]],
        "composition_conditioned_context_rescue"
    )

    wgk_id <- paste0(
        "contig_7_sORF_", coord_map[["7_wgk"]]$start, "_",
        coord_map[["7_wgk"]]$end, "_plus"
    )
    wgk_row <- cand_tbl[cand_tbl[["protein_id"]] == wgk_id, , drop = FALSE]
    expect_equal(nrow(wgk_row), 1L)
    expect_true(wgk_row[["is_high_confidence"]])
    expect_true(wgk_row[["evidence_wgk_rsam_six_frame_rescue"]])

    mbnc_id <- paste0(
        "contig_7_sORF_", coord_map[["7_mbnc"]]$start, "_",
        coord_map[["7_mbnc"]]$end, "_plus"
    )
    mbnc_row <- cand_tbl[cand_tbl[["protein_id"]] == mbnc_id, , drop = FALSE]
    expect_equal(nrow(mbnc_row), 1L)
    expect_true(mbnc_row[["is_high_confidence"]])
    expect_true(mbnc_row[["evidence_mbnc_methanobactin_rescue"]])

    strong_row <- cand_tbl[
        cand_tbl[["protein_id"]] == "contig_7_10", , drop = FALSE
    ]
    expect_equal(nrow(strong_row), 1L)
    expect_true(strong_row[["is_high_confidence"]])
    expect_equal(strong_row[["evidence_precursor_hmm_class"]], "strong_e1e10")
})
