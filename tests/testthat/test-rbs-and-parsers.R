test_that("score_shine_dalgarno_rbs distinguishes strong and weak sites", {
    scored <- score_shine_dalgarno_rbs(c(
        "AAGGAGGTGATC",
        "AGGAGAAAAAAA",
        "TTTTTTTTTTTT"
    ))
    expect_equal(nrow(scored), 3L)
    expect_equal(scored$rbs_motif_class, c("exact", "exact", "none"))
    expect_true(scored$rbs_score[1L] >= 0.85)
    expect_true(scored$rbs_score[3L] < 0.01)

    empty_scored <- score_shine_dalgarno_rbs(character())
    expect_equal(nrow(empty_scored), 0L)
})

test_that("build_sample_sheet and parsers preserve explicit genome_id", {
    toy_root <- system.file("extdata", "toy_loci", package = "RiPPcall")
    sample_sheet <- build_sample_sheet(
        fasta_dir = file.path(toy_root, "fasta"),
        gff_dir = file.path(toy_root, "gff"),
        faa_dir = file.path(toy_root, "faa"),
        domtblout_dir = file.path(toy_root, "domtblout")
    )
    expect_equal(nrow(sample_sheet), 3L)
    expect_equal(
        sort(sample_sheet$genome_id),
        c("BGC0001201", "BGC0002099", "BGC0002640")
    )

    gff_gr <- parse_prodigal_gff(
        sample_sheet$gff_path[sample_sheet$genome_id == "BGC0002640"],
        genome_id = "multi_contig_assembly"
    )
    expect_true(methods::is(gff_gr, "GRanges"))
    expect_true(all(
        S4Vectors::mcols(gff_gr)$genome_id == "multi_contig_assembly"
    ))

    dom_tbl <- parse_hmmer_domtblout(
        sample_sheet$domtblout_path[sample_sheet$genome_id == "BGC0002640"],
        genome_id = "multi_contig_assembly"
    )
    expect_true(all(dom_tbl$genome_id == "multi_contig_assembly"))
    expect_true(
        all(startsWith(dom_tbl$protein_uuid, "multi_contig_assembly::"))
    )
})

test_that("load_default_hmm_manifest enforces YknX efflux adaptor gates", {
    manifest <- load_default_hmm_manifest()
    yknx_rule <- manifest$efflux_adaptors
    expect_equal(yknx_rule$query_name[1L], "HH_YknX")
    expect_equal(yknx_rule$pfam_accession[1L], "PF25982.2")
    expect_equal(yknx_rule$min_protein_length_aa[1L], 250L)
    expect_equal(yknx_rule$max_evalue[1L], 1e-5)
    expect_equal(yknx_rule$min_hmm_coverage[1L], 0.50)

    passing_hit <- tibble::tibble(
        genome_id = "toy_yknx",
        target_name = "contig1_5",
        target_acc = "-",
        target_length_aa = 404L,
        query_name = "HH_YknX",
        query_acc = "PF25982.2",
        query_length_hmm = 85L,
        evalue_full = 2.3e-22,
        score_full = 68.7,
        i_evalue = 2.5e-22,
        hmm_from = 1L,
        hmm_to = 85L,
        ali_from = 10L,
        ali_to = 94L,
        protein_uuid = "toy_yknx::contig1_5",
        hmm_coverage = 1.0
    )
    short_weak_hit <- tibble::tibble(
        genome_id = "toy_short_yknx",
        target_name = "contig1_88",
        target_acc = "-",
        target_length_aa = 215L,
        query_name = "HH_YknX",
        query_acc = "PF25982.2",
        query_length_hmm = 85L,
        evalue_full = 2.9e-3,
        score_full = 15.6,
        i_evalue = 3.1e-3,
        hmm_from = 1L,
        hmm_to = 48L,
        ali_from = 10L,
        ali_to = 57L,
        protein_uuid = "toy_short_yknx::contig1_88",
        hmm_coverage = 0.5647
    )

    prod_gr <- GenomicRanges::GRanges(
        seqnames = c("contig1", "contig1"),
        ranges = IRanges::IRanges(
            start = c(100L, 1500L),
            end = c(1311L, 1712L)
        ),
        strand = c("+", "+"),
        gff_feature_id = c("1_5", "1_6"),
        protein_id = c("contig1_5", "contig1_6"),
        start_type = c("ATG", "ATG"),
        genome_id = c("toy_yknx", "toy_yknx")
    )
    anc_ok <- RiPPcall:::resolve_single_genome_anchors(
        prodigal_ranges = prod_gr,
        significant_hmms = passing_hit[passing_hit$evalue_full < 1e-5, ],
        hmm_manifest = manifest
    )
    expect_equal(length(anc_ok$anchor_ranges), 1L)
    expect_equal(
        S4Vectors::mcols(anc_ok$anchor_ranges)$anchor_role,
        "accessory_c39_rre_seeded"
    )

    anc_fail <- RiPPcall:::resolve_single_genome_anchors(
        prodigal_ranges = prod_gr,
        significant_hmms = short_weak_hit[
            short_weak_hit$evalue_full < 1e-5,
        ],
        hmm_manifest = manifest
    )
    expect_equal(length(anc_fail$anchor_ranges), 0L)
})

test_that("parse_hmmer_domtblout rejects hmmscan and parses hmmsearch", {
    hit_row <- paste(
        c(
            "contig1_1", "-", "120", "LanM", "PF05147.1", "200",
            "1.2e-20", "70.5", "0.0", "1", "1", "1e-20", "1.5e-20",
            "70.1", "0.0", "1", "200", "1", "110", "1", "115",
            "0.90", "hypothetical"
        ),
        collapse = " "
    )

    hmmscan_path <- tempfile(fileext = "_domtblout.txt")
    hmmsearch_path <- tempfile(fileext = "_domtblout.txt")
    plain_path <- tempfile(fileext = "_domtblout.txt")
    on.exit(unlink(c(hmmscan_path, hmmsearch_path, plain_path)), add = TRUE)

    writeLines(c(hit_row, "# Program:         hmmscan"), hmmscan_path)
    writeLines(c(hit_row, "# Program:         hmmsearch"), hmmsearch_path)
    writeLines(hit_row, plain_path)

    expect_error(
        parse_hmmer_domtblout(hmmscan_path, genome_id = "test_genome"),
        "hmmsearch --domtblout"
    )

    parsed_search <- parse_hmmer_domtblout(
        hmmsearch_path,
        genome_id = "test_genome"
    )
    expect_equal(nrow(parsed_search), 1L)
    expect_equal(parsed_search$target_name, "contig1_1")
    expect_equal(parsed_search$query_name, "LanM")
    expect_equal(parsed_search$hmm_coverage, 1.0)

    parsed_plain <- parse_hmmer_domtblout(
        plain_path,
        genome_id = "test_genome"
    )
    expect_equal(nrow(parsed_plain), 1L)
    expect_equal(parsed_plain$target_name, "contig1_1")
})
