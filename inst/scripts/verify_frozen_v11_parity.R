#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(RiPPcall)
    library(BiocParallel)
    library(Biostrings)
    library(S4Vectors)
})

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
    stop("Frozen V11 benchmark .qs2 reference files not found in: ", results_dir)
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

message("=== [1/3] Running Default RiPPcall Across All 50 Polar Genomes ===")
polar_locus <- call_ripp_loci(
    sample_sheet = polar_sheet,
    run_short_orf_motif_scanners = TRUE,
    strict_all_three_nulls_only = FALSE,
    bp_param = bp_backend
)

message("=== [2/3] Running Default RiPPcall Across All 28 Sentinel MIBiG Loci ===")
sent_locus <- call_ripp_loci(
    sample_sheet = sentinel_sheet,
    run_short_orf_motif_scanners = TRUE,
    strict_all_three_nulls_only = FALSE,
    bp_param = bp_backend
)

message("=== [3/3] Running Conservative Filter Across All 28 Sentinel MIBiG Loci ===")
sent_strict <- call_ripp_loci(
    sample_sheet = sentinel_sheet,
    run_short_orf_motif_scanners = TRUE,
    strict_all_three_nulls_only = TRUE,
    bp_param = bp_backend
)

# Read qs2 references after MulticoreParam runs to avoid fork thread contention
frozen_df <- qs2::qs_read(frozen_df_path, nthreads = 1L)
frozen_part <- qs2::qs_read(frozen_part_path, nthreads = 1L)

polar_hc <- as.data.frame(polar_locus, slot_name = "high_confidence_precursors")
polar_exp <- as.data.frame(polar_locus, slot_name = "exploratory_hypotheses")
polar_op <- as.data.frame(polar_locus, slot_name = "coordinated_operons")

frozen_polar_df_hc <- frozen_df[
    !grepl("^BGC0", frozen_df[["genome_id"]]) &
        (frozen_df[["is_priority_hit"]] %in% TRUE),
    ,
    drop = FALSE
]
frozen_polar_part_hc <- frozen_part[
    !grepl("^BGC0", frozen_part[["genome_id"]]) &
        (frozen_part[["candidate_category"]] %in%
            c("high_confidence_core", "high_confidence_short_orf_motif")),
    ,
    drop = FALSE
]
frozen_polar_exp <- frozen_part[
    !grepl("^BGC0", frozen_part[["genome_id"]]) &
        (frozen_part[["candidate_category"]] == "exploratory_hypothesis"),
    ,
    drop = FALSE
]

polar_df_uuid_diff <- c(
    setdiff(polar_hc[["candidate_uuid"]], frozen_polar_df_hc[["uuid"]]),
    setdiff(frozen_polar_df_hc[["uuid"]], polar_hc[["candidate_uuid"]])
)
polar_part_uuid_diff <- c(
    setdiff(polar_hc[["candidate_uuid"]], frozen_polar_part_hc[["uuid"]]),
    setdiff(frozen_polar_part_hc[["uuid"]], polar_hc[["candidate_uuid"]])
)
polar_sha_diff <- c(
    setdiff(
        polar_hc[["candidate_sha256_id"]],
        frozen_polar_part_hc[["candidate_sha256_id"]]
    ),
    setdiff(
        frozen_polar_part_hc[["candidate_sha256_id"]],
        polar_hc[["candidate_sha256_id"]]
    )
)
polar_exp_uuid_diff <- c(
    setdiff(polar_exp[["candidate_uuid"]], frozen_polar_exp[["uuid"]]),
    setdiff(frozen_polar_exp[["uuid"]], polar_exp[["candidate_uuid"]])
)
polar_exp_sha_diff <- c(
    setdiff(
        polar_exp[["candidate_sha256_id"]],
        frozen_polar_exp[["candidate_sha256_id"]]
    ),
    setdiff(
        frozen_polar_exp[["candidate_sha256_id"]],
        polar_exp[["candidate_sha256_id"]]
    )
)
polar_coord_n <- sum(
    polar_op[["is_coordinated_multi_precursor"]] %in% TRUE
)

# Confirm GCA_053580565.1 raw ThiF-EEN DNA match is suppressed at rbs_score = 0.146
gca_fa <- Biostrings::readDNAStringSet(
    file.path(polar_fa_dir, "GCA_053580565.1_ASM5358056v1_genomic.fa")
)
names(gca_fa) <- sub("\\s.*$", "", names(gca_fa))
gca_contig <- gca_fa[["JBMDUT010000046.1"]]
gca_upstream <- toupper(as.character(Biostrings::subseq(gca_contig, 1998L, 2009L)))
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
        "50-Polar parity: HC=%d | shortORF=%d (GCA_053580565.1 rbs=%.3f suppressed) | ",
        "regions=%d | coord=%d | df_uuid_diffs=%d | part_uuid_diffs=%d | sha_diffs=%d | ",
        "exp=%d (exp_uuid_diffs=%d, exp_sha_diffs=%d)"
    ),
    nrow(polar_hc),
    length(short_orf_motif_calls(polar_locus)),
    gca_rbs,
    nrow(polar_op),
    polar_coord_n,
    length(polar_df_uuid_diff),
    length(polar_part_uuid_diff),
    length(polar_sha_diff),
    nrow(polar_exp),
    length(polar_exp_uuid_diff),
    length(polar_exp_sha_diff)
))

stopifnot(
    nrow(polar_hc) == 269L,
    length(short_orf_motif_calls(polar_locus)) == 0L,
    nrow(polar_op) == 174L,
    polar_coord_n == 12L,
    length(polar_df_uuid_diff) == 0L,
    length(polar_part_uuid_diff) == 0L,
    length(polar_sha_diff) == 0L,
    nrow(polar_exp) == 16882L,
    length(polar_exp_uuid_diff) == 0L,
    length(polar_exp_sha_diff) == 0L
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
    "28-Sentinel parity: HC=%d/%d | hc_sha_diffs=%d | core_uuid_diffs=%d | exp=%d/%d (exp_sha_diffs=%d, exp_uuid_diffs=%d) | coord_multi=%s",
    nrow(sent_hc), nrow(frozen_sent_hc),
    length(sent_hc_sha_diff), length(sent_core_uuid_diff),
    nrow(sent_exp), nrow(frozen_sent_exp),
    length(sent_exp_sha_diff), length(sent_exp_uuid_diff),
    paste(observed_coord_multi, collapse = ",")
))
stopifnot(
    length(sent_hc_sha_diff) == 0L,
    length(sent_core_uuid_diff) == 0L,
    length(sent_exp_sha_diff) == 0L,
    length(sent_exp_uuid_diff) == 0L,
    setequal(observed_coord_multi, expected_coord_multi)
)

strict_hc <- as.data.frame(sent_strict, slot_name = "high_confidence_precursors")
stopifnot(
    !"BGC0000585" %in% strict_hc[["genome_id"]],
    !"BGC0000569" %in% strict_hc[["genome_id"]],
    !"BGC0000470::BGC0000470_sORF_6124_6249_plus" %in% strict_hc[["candidate_uuid"]],
    all(c("BGC0002084", "BGC0002099", "BGC0002631", "BGC0002317") %in%
        strict_hc[["genome_id"]])
)
message("Conservative filter parity: PASSED (SagD C-tail + single-observation monitor excluded cleanly)")
message("ALL FROZEN V11 PARITY CHECKS PASSED WITH 0 DIFFS!")
