#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(RiPPcall)
    library(BiocParallel)
    library(Biostrings)
    library(S4Vectors)
})

cli_args <- commandArgs(trailingOnly = TRUE)
run_full_mibig <- "--full_mibig" %in% cli_args

benchmark_root <- Sys.getenv(
    "RIPPCALL_BENCHMARK_DIR",
    unset = path.expand("~/Documents/antarctic_ripp_space")
)
results_dir <- file.path(benchmark_root, "04_results/pilot_batch_v3")
polar_fa_dir <- file.path(benchmark_root, "01_data/pilot_batch_v3")
mibig_fa_dir <- file.path(
    benchmark_root, "01_data/benchmark_mibig/input_pilot_1814"
)
gff_dir <- file.path(results_dir, "gff")
faa_dir <- file.path(results_dir, "faa")
domtbl_dir <- file.path(results_dir, "hmmer")

frozen_df_path <- file.path(results_dir, "scored_candidates_df_v11.qs2")
part_candidates <- list.files(
    results_dir,
    pattern = "^scored_candidates_t.*_v11\\.qs2$",
    full.names = TRUE
)
if (length(part_candidates) == 0L || !file.exists(frozen_df_path)) {
    stop(
        "Frozen V11 benchmark .qs2 reference files not found in: ",
        results_dir
    )
}
frozen_part_path <- part_candidates[1L]

polar_fa_files <- list.files(
    polar_fa_dir,
    pattern = "\\.fa$",
    full.names = TRUE
)
polar_ids <- sort(sub("\\.fa$", "", basename(polar_fa_files)))
stopifnot(length(polar_ids) == 50L)

build_explicit_sheet <- function(target_ids, fasta_dir) {
    tibble::tibble(
        genome_id = target_ids,
        fasta_path = file.path(fasta_dir, paste0(target_ids, ".fa")),
        gff_path = file.path(gff_dir, paste0(target_ids, ".gff")),
        faa_path = file.path(faa_dir, paste0(target_ids, ".faa")),
        domtblout_path = file.path(
            domtbl_dir, paste0(target_ids, "_domtblout.txt")
        )
    )
}

polar_sheet <- build_explicit_sheet(polar_ids, polar_fa_dir)
sentinel_ids <- c(
    "BGC0002442", "BGC0002447", "BGC0002524", "BGC0002084", "BGC0002099",
    "BGC0002631", "BGC0000585", "BGC0002317", "BGC0001929", "BGC0000470",
    "BGC0000569", "BGC0002004", "BGC0002704", "BGC0001091", "BGC0002044",
    "BGC0002300", "BGC0000193", "BGC0000700", "BGC0001018", "BGC0002497",
    "BGC0000488", "BGC0003097", "BGC0001632", "BGC0002551", "BGC0002640",
    "BGC0002663", "BGC0002700", "BGC0000502"
)
sentinel_sheet <- build_explicit_sheet(sentinel_ids, mibig_fa_dir)

worker_count <- max(1L, min(8L, parallel::detectCores(logical = FALSE)))
bp_backend <- BiocParallel::MulticoreParam(workers = worker_count)

message("=== [1] Running Default RiPPcall Across All 50 Polar Genomes ===")
polar_locus <- call_ripp_loci(
    sample_sheet = polar_sheet,
    run_short_orf_motif_scanners = TRUE,
    strict_all_three_nulls_only = FALSE,
    bp_param = bp_backend
)

message("=== [2] Running Default RiPPcall Across 28 Sentinel MIBiG Loci ===")
sent_locus <- call_ripp_loci(
    sample_sheet = sentinel_sheet,
    run_short_orf_motif_scanners = TRUE,
    strict_all_three_nulls_only = FALSE,
    bp_param = bp_backend
)

message("=== [3] Running Conservative Filter Across 28 Sentinel MIBiG Loci ===")
sent_strict <- call_ripp_loci(
    sample_sheet = sentinel_sheet,
    run_short_orf_motif_scanners = TRUE,
    strict_all_three_nulls_only = TRUE,
    bp_param = bp_backend
)

mibig_locus <- NULL
mibig_ids <- character()
if (run_full_mibig) {
    mibig_fa_files <- list.files(
        mibig_fa_dir,
        pattern = "\\.fa$",
        full.names = TRUE
    )
    mibig_ids <- sort(sub("\\.fa$", "", basename(mibig_fa_files)))
    stopifnot(length(mibig_ids) == 1814L)
    mibig_sheet <- build_explicit_sheet(mibig_ids, mibig_fa_dir)
    message("=== [4] Running Default RiPPcall Across All 1,814 MIBiG Loci ===")
    mibig_locus <- call_ripp_loci(
        sample_sheet = mibig_sheet,
        run_short_orf_motif_scanners = TRUE,
        strict_all_three_nulls_only = FALSE,
        bp_param = bp_backend
    )
}

# Read qs2 references after MulticoreParam runs to avoid fork thread contention
frozen_part <- qs2::qs_read(frozen_part_path, nthreads = 1L)

polar_hc <- as.data.frame(polar_locus, slot_name = "high_confidence_precursors")
polar_exp <- as.data.frame(polar_locus, slot_name = "exploratory_hypotheses")
polar_op <- as.data.frame(polar_locus, slot_name = "coordinated_operons")

frozen_polar_part_hc <- frozen_part[
    !grepl("^BGC0", frozen_part[["genome_id"]]) &
        (frozen_part[["candidate_category"]] %in%
            c("high_confidence_core", "high_confidence_short_orf_motif")),
    ,
    drop = FALSE
]

expected_polar_dropped <- c(
    "GCA_057502845.1_ASM5750284v1_genomic::JBVVVR010000004.1_5",
    "GCA_057502845.1_ASM5750284v1_genomic::JBVVVR010000015.1_41",
    "GCF_030295745.1_ASM3029574v1_genomic::NZ_AP027291.1_881",
    "GCF_053580485.1_ASM5358048v1_genomic::NZ_JBMDUV010000017.1_20"
)
expected_polar_gained <- c(
    "P5386_JMF-2205-11-0021A-ONT::contig_4_sORF_7248119_7248226_plus",
    "UVA14_JMF-2209-13-0026A-ONT::contig_1_sORF_4488742_4488813_plus"
)
observed_polar_dropped <- setdiff(
    frozen_polar_part_hc[["uuid"]],
    polar_hc[["candidate_uuid"]]
)
observed_polar_gained <- setdiff(
    polar_hc[["candidate_uuid"]],
    frozen_polar_part_hc[["uuid"]]
)
polar_coord_n <- sum(
    polar_op[["is_coordinated_multi_precursor"]] %in% TRUE
)

# Confirm GCA_053580565.1 raw ThiF-EEN match is suppressed at rbs_score = 0.146
gca_fa <- Biostrings::readDNAStringSet(
    file.path(polar_fa_dir, "GCA_053580565.1_ASM5358056v1_genomic.fa")
)
names(gca_fa) <- sub("\\s.*$", "", names(gca_fa))
gca_contig <- gca_fa[["JBMDUT010000046.1"]]
gca_upstream <- toupper(
    as.character(Biostrings::subseq(gca_contig, 1998L, 2009L))
)
gca_coding <- Biostrings::subseq(gca_contig, 2013L, 2084L)
gca_aa <- as.character(Biostrings::translate(gca_coding))
gca_rbs <- round(score_shine_dalgarno_rbs(gca_upstream)[["rbs_score"]][1L], 3)

stopifnot(
    identical(gca_upstream, "GGTGATCTGTGG"),
    identical(gca_aa, "MGRLGRIVIEGGQRMTEENMATHS"),
    identical(gca_rbs, 0.146),
    gca_rbs < 0.65
)

message(sprintf(
    paste0(
        "50-Polar clean multi-contig: HC=%d | shortORF=%d ",
        "(GCA_053580565.1 rbs=%.3f suppressed) | regions=%d | coord=%d | ",
        "dropped=%d (PqqD/trunc_maturase FPs) | gained=%d (SagD C-tail) | ",
        "exp=%d"
    ),
    nrow(polar_hc),
    length(short_orf_motif_calls(polar_locus)),
    gca_rbs,
    nrow(polar_op),
    polar_coord_n,
    length(observed_polar_dropped),
    length(observed_polar_gained),
    nrow(polar_exp)
))

stopifnot(
    nrow(polar_hc) == 267L,
    length(short_orf_motif_calls(polar_locus)) == 0L,
    nrow(polar_op) == 170L,
    polar_coord_n == 12L,
    nrow(polar_exp) == 16419L,
    setequal(observed_polar_dropped, expected_polar_dropped),
    setequal(observed_polar_gained, expected_polar_gained),
    !any(expected_polar_dropped %in% polar_hc[["candidate_uuid"]]),
    all(expected_polar_gained %in% polar_hc[["candidate_uuid"]])
)

sent_hc <- as.data.frame(sent_locus, slot_name = "high_confidence_precursors")
sent_core <- sent_hc[
    sent_hc[["confidence_category"]] == "high_confidence_core",
    ,
    drop = FALSE
]
sent_exp <- as.data.frame(sent_locus, slot_name = "exploratory_hypotheses")
sent_op <- as.data.frame(sent_locus, slot_name = "coordinated_operons")

frozen_sent_hc <- frozen_part[
    (frozen_part[["genome_id"]] %in% sentinel_ids) &
        (frozen_part[["candidate_category"]] %in%
            c("high_confidence_core", "high_confidence_short_orf_motif")),
    ,
    drop = FALSE
]
frozen_sent_core <- frozen_sent_hc[
    frozen_sent_hc[["candidate_category"]] == "high_confidence_core",
    ,
    drop = FALSE
]
frozen_sent_exp <- frozen_part[
    (frozen_part[["genome_id"]] %in% sentinel_ids) &
        (frozen_part[["candidate_category"]] == "exploratory_hypothesis"),
    ,
    drop = FALSE
]

sent_hc_sha_diff <- c(
    setdiff(
        sent_hc[["candidate_sha256_id"]],
        frozen_sent_hc[["candidate_sha256_id"]]
    ),
    setdiff(
        frozen_sent_hc[["candidate_sha256_id"]],
        sent_hc[["candidate_sha256_id"]]
    )
)
sent_core_uuid_diff <- c(
    setdiff(sent_core[["candidate_uuid"]], frozen_sent_core[["uuid"]]),
    setdiff(frozen_sent_core[["uuid"]], sent_core[["candidate_uuid"]])
)
norm_frozen_sent_uuids <- sub(
    "::o[a-z]+::",
    "::short_orf_motif::",
    frozen_sent_hc[["uuid"]]
)
sent_hc_uuid_diff <- c(
    setdiff(sent_hc[["candidate_uuid"]], norm_frozen_sent_uuids),
    setdiff(norm_frozen_sent_uuids, sent_hc[["candidate_uuid"]])
)
sent_exp_sha_diff <- c(
    setdiff(
        sent_exp[["candidate_sha256_id"]],
        frozen_sent_exp[["candidate_sha256_id"]]
    ),
    setdiff(
        frozen_sent_exp[["candidate_sha256_id"]],
        sent_exp[["candidate_sha256_id"]]
    )
)
sent_exp_uuid_diff <- c(
    setdiff(sent_exp[["candidate_uuid"]], frozen_sent_exp[["uuid"]]),
    setdiff(frozen_sent_exp[["uuid"]], sent_exp[["candidate_uuid"]])
)

expected_coord_multi <- c(
    "BGC0000502", "BGC0002640", "BGC0002663", "BGC0002700"
)
observed_coord_multi <- sort(unique(sent_op[["genome_id"]][
    sent_op[["is_coordinated_multi_precursor"]] %in% TRUE
]))

message(sprintf(
    paste0(
        "28-Sentinel parity: HC=%d/%d | hc_sha_diffs=%d | ",
        "core_uuid_diffs=%d | hc_uuid_diffs=%d | exp=%d/%d ",
        "(exp_sha_diffs=%d, exp_uuid_diffs=%d) | coord_multi=%s"
    ),
    nrow(sent_hc), nrow(frozen_sent_hc),
    length(sent_hc_sha_diff), length(sent_core_uuid_diff),
    length(sent_hc_uuid_diff),
    nrow(sent_exp), nrow(frozen_sent_exp),
    length(sent_exp_sha_diff), length(sent_exp_uuid_diff),
    paste(observed_coord_multi, collapse = ",")
))
stopifnot(
    length(sent_hc_sha_diff) == 0L,
    length(sent_core_uuid_diff) == 0L,
    length(sent_hc_uuid_diff) == 0L,
    length(sent_exp_sha_diff) == 0L,
    length(sent_exp_uuid_diff) == 0L,
    setequal(observed_coord_multi, expected_coord_multi)
)

strict_hc <- as.data.frame(
    sent_strict,
    slot_name = "high_confidence_precursors"
)
stopifnot(
    !"BGC0000585" %in% strict_hc[["genome_id"]],
    !"BGC0000569" %in% strict_hc[["genome_id"]],
    !"BGC0000470::BGC0000470_sORF_6124_6249_plus" %in%
        strict_hc[["candidate_uuid"]],
    all(c("BGC0002084", "BGC0002099", "BGC0002631", "BGC0002317") %in%
        strict_hc[["genome_id"]])
)
message("Conservative filter parity: PASSED")

if (run_full_mibig) {
    mibig_hc <- as.data.frame(
        mibig_locus,
        slot_name = "high_confidence_precursors"
    )
    mibig_exp <- as.data.frame(
        mibig_locus,
        slot_name = "exploratory_hypotheses"
    )
    mibig_op <- as.data.frame(
        mibig_locus,
        slot_name = "coordinated_operons"
    )

    frozen_mibig_hc <- frozen_part[
        (frozen_part[["genome_id"]] %in% mibig_ids) &
            (frozen_part[["candidate_category"]] %in%
                c("high_confidence_core", "high_confidence_short_orf_motif")),
        ,
        drop = FALSE
    ]
    frozen_mibig_exp <- frozen_part[
        (frozen_part[["genome_id"]] %in% mibig_ids) &
            (frozen_part[["candidate_category"]] == "exploratory_hypothesis"),
        ,
        drop = FALSE
    ]

    full_hc_sha_diff <- c(
        setdiff(
            mibig_hc[["candidate_sha256_id"]],
            frozen_mibig_hc[["candidate_sha256_id"]]
        ),
        setdiff(
            frozen_mibig_hc[["candidate_sha256_id"]],
            mibig_hc[["candidate_sha256_id"]]
        )
    )
    norm_full_uuids <- sub(
        "::o[a-z]+::",
        "::short_orf_motif::",
        frozen_mibig_hc[["uuid"]]
    )
    full_hc_uuid_diff <- c(
        setdiff(mibig_hc[["candidate_uuid"]], norm_full_uuids),
        setdiff(norm_full_uuids, mibig_hc[["candidate_uuid"]])
    )
    full_exp_sha_diff <- c(
        setdiff(
            mibig_exp[["candidate_sha256_id"]],
            frozen_mibig_exp[["candidate_sha256_id"]]
        ),
        setdiff(
            frozen_mibig_exp[["candidate_sha256_id"]],
            mibig_exp[["candidate_sha256_id"]]
        )
    )
    full_exp_uuid_diff <- c(
        setdiff(mibig_exp[["candidate_uuid"]], frozen_mibig_exp[["uuid"]]),
        setdiff(frozen_mibig_exp[["uuid"]], mibig_exp[["candidate_uuid"]])
    )

    neg_manifest <- readr::read_csv(
        file.path(
            benchmark_root,
            "04_results/benchmark_mibig_v3",
            "biological_scoring_matrix_v4_negatives_full.csv"
        ),
        show_col_types = FALSE
    )
    neg_ids <- neg_manifest[[1L]]
    pos_manifest <- readr::read_csv(
        file.path(
            benchmark_root,
            "04_results/benchmark_mibig_v3",
            "biological_scoring_matrix_v4_positives.csv"
        ),
        show_col_types = FALSE
    )
    pos_ids <- pos_manifest[[1L]]
    hn_fp_ids <- sort(unique(intersect(mibig_hc[["genome_id"]], neg_ids)))
    hn_multi_n <- sum(
        (mibig_op[["genome_id"]] %in% neg_ids) &
            (mibig_op[["is_coordinated_multi_precursor"]] %in% TRUE)
    )
    pos_coord_n <- sum(
        (mibig_op[["genome_id"]] %in% pos_ids) &
            (mibig_op[["is_coordinated_multi_precursor"]] %in% TRUE)
    )

    message(sprintf(
        paste0(
            "1,814-MIBiG full parity: HC=%d/%d (sha_diffs=%d, uuid_diffs=%d) | ",
            "exp=%d/%d (sha_diffs=%d, uuid_diffs=%d) | HN_FPs=%d/1465 (%s) | ",
            "coord_pos=%d | coord_hn=%d"
        ),
        nrow(mibig_hc), nrow(frozen_mibig_hc),
        length(full_hc_sha_diff), length(full_hc_uuid_diff),
        nrow(mibig_exp), nrow(frozen_mibig_exp),
        length(full_exp_sha_diff), length(full_exp_uuid_diff),
        length(hn_fp_ids), paste(hn_fp_ids, collapse = ","),
        pos_coord_n, hn_multi_n
    ))

    stopifnot(
        nrow(mibig_hc) == 569L,
        length(full_hc_sha_diff) == 0L,
        length(full_hc_uuid_diff) == 0L,
        nrow(mibig_exp) == 13944L,
        length(full_exp_sha_diff) == 0L,
        length(full_exp_uuid_diff) == 0L,
        identical(hn_fp_ids, c("BGC0000193", "BGC0000700", "BGC0001018", "BGC0002497")),
        pos_coord_n == 71L,
        hn_multi_n == 0L
    )
}

message("ALL BENCHMARK PARITY AND CLEAN MULTI-CONTIG POLAR CHECKS PASSED!")
