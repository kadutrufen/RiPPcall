test_that("call_ripp_loci, RiPPLocus accessors, and export work on toy dataset", {
    expect_true(methods::is(toy_ripp_locus, "RiPPLocus"))
    expect_true(validObject(toy_ripp_locus))

    hc_gr <- high_confidence_precursors(toy_ripp_locus)
    core_gr <- core_precursors(toy_ripp_locus)
    motif_gr <- short_orf_motif_calls(toy_ripp_locus)
    exp_gr <- exploratory_hypotheses(toy_ripp_locus)
    op_gr <- coordinated_operons(toy_ripp_locus)
    meta <- call_metadata(toy_ripp_locus)

    expect_equal(length(hc_gr), 3L)
    expect_equal(length(core_gr), 2L)
    expect_equal(length(motif_gr), 1L)
    expect_equal(length(exp_gr), 21L)
    expect_equal(length(op_gr), 2L)
    expect_equal(meta$genome_count, 3L)
    expect_equal(nchar(meta$hmm_manifest_checksum), 64L)

    op_df <- as.data.frame(toy_ripp_locus, slot_name = "coordinated_operons")
    expect_true(
        op_df$is_coordinated_multi_precursor[op_df$genome_id == "BGC0002640"]
    )
    expect_false(
        op_df$is_coordinated_multi_precursor[op_df$genome_id == "BGC0002099"]
    )

    expect_output(show(toy_ripp_locus), "RiPPLocus object")

    out_dir <- tempfile("rippcall_test_export_")
    written <- export_ripp_calls(toy_ripp_locus, out_dir, write_qs2 = FALSE)
    expect_true(all(file.exists(unname(written))))
})
