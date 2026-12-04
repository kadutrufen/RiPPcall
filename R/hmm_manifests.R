normalize_hmmer_profile_name <- function(profile_names) {
    cleaned_names <- stringr::str_replace(profile_names, "^TIGR_TIGR", "TIGR")
    stringr::str_replace(cleaned_names, "^PGAP_TIGR", "TIGR")
}

read_manifest_rule_map <- function(rules_tsv_path) {
    rules_table <- readr::read_tsv(
        rules_tsv_path,
        col_types = readr::cols(
            rule_key = readr::col_character(),
            rule_value = readr::col_character()
        ),
        progress = FALSE
    )
    stats::setNames(rules_table[["rule_value"]], rules_table[["rule_key"]])
}

split_csv_rule_entry <- function(rule_value) {
    split_items <- unlist(
        stringr::str_split(rule_value, ","),
        use.names = FALSE
    )
    trimmed_items <- stringr::str_trim(split_items)
    trimmed_items[nzchar(trimmed_items)]
}

classify_hmm_profile_roles <- function(profile_names) {
    unique_names <- sort(unique(as.character(profile_names)))
    if (length(unique_names) == 0L) {
        return(list(
            core_maturases = character(),
            fused_anchors = character(),
            precursor_domains = character(),
            recognition_rre = character(),
            defense_transport = character()
        ))
    }
    norm_names <- normalize_hmmer_profile_name(unique_names)

    excluded_terms <- c(
        "conj_TIGR", "ColdAdp", "heterocyst", "SporReg", "QueE", "Hyd[EG]",
        "HemZ", "TYW1", "NirJ", "Cfr\\b", "BssD", "desII", "GDGT",
        "sulfatase", "Allantoicase", "Patatin", "Arrestin", "TIM-barrel",
        "Perred", "polyferre", "lipo_6_6", "DAP_epimerase", "MurL_epimerase",
        "YcaO_for_S12", "C_S_lyase_PatB", "CellAnchor", "MapZStrp", "MapZ",
        "^Epimerase$", "^Epimerase_2$", "^Radical_SAM$", "^Radical_SAM_2$",
        "^Radical_SAM_C$", "^Radical_SAM_N$", "^Radical_SAM_N2$",
        "^ATP-grasp$", "^ATP-grasp_[0-9]+$", "^ATPgrasp_N$", "^ATPgrasp_Ter$",
        "^ATPgrasp_TupA$", "^ATPgrasp_YheCD$", "^ATPgrasp_ST$",
        "^ATPgrasp_IQCH$", "RelB", "transactiv", "Lanti_SCO0268", "Plant",
        "Planc", "SPATA", "Spatacsin", "Borrelia", "barrel", "ferredox",
        "bHLH", "DNAJC11", "G-patch", "MOV-10", "MTR4", "Ski2", "STIV_turret",
        "LANA1", "PrrA", "SpoVIF", "Island", "TIGR03623", "TIGR03624",
        "TIGR03790", "TIGR03792", "phenyl_ABC_PedC", "FAProxCypCBc",
        "lanmdlnLanM", "^YcaO_C$", "^PatA_N$"
    )
    excluded_pattern <- stringr::regex(
        paste(excluded_terms, collapse = "|"),
        ignore_case = TRUE
    )

    precursor_terms <- c(
        "Lant_leader", "lant_leader", "LD_lanti_pre", "lasso_leader",
        "lant_II_LchA2", "lant_SP_1948", "HEC_x9_TCC_lant", "J25_fam_lasso",
        "lario_lasso", "rhodolasso", "lasso_albusnod", "lasso_benenodin",
        "lasso_burhizin", "lasso_cyano", "lasso_PadeA", "aroma_sacti_dom",
        "sacti_RiPP_CxC", "StsA_sacti", "streptosactin", "Sublancin",
        "thiovirid_RiPP", "rSAM_RiPP_HGH", "rSAM_RiPP_KGR", "rSAM_RiPP_SSH",
        "rSAM_RiPP_TQQ", "Thiopep_pre", "thiopep_precurs", "Microcin",
        "E492_microcin", "microcin_B17", "omphalotin_tail", "^MccV$",
        "circ_ocin_uber", "Bacteriocin_IId", "BacteriocIIc_cy",
        "SapB_AmfS_lanti", "^RamS$", "lanthi_III_b", "tryptorubin_fam",
        "PGAP_TfxA_RiPP", "PGAP_daptide_Mpa1", "PGAP_daptide_Mpa2",
        "PGAP_daptide_Mpa3", "PGAP_daptide_123", "PGAP_cittilin_RiPP",
        "PGAP_streptamidine", "PGAP_pren_cyc_PirE", "PGAP_Moor_cyan_RiPP",
        "PGAP_linaridin_CypA", "PGAP_linaridin_RiPP", "TIGR03731",
        "TIGR03893", "TIGR03898", "TIGR04363", "TIGR04451", "TIGR03601",
        "TIGR03602", "TIGR03795", "TIGR04071", "TIGR04495", "TIGR03651",
        "Bacteriocin_II$", "Bacteriocin_IIc", "Bacteriocin_IIi",
        "PGAP_aureocin_A53", "PGAP_bacteriocin_sig", "Enterotoxin_ST",
        "Lantibiotic_a", "PGAP_plantaricin", "L_biotic_typeA", "LcnG-beta",
        "PGAP_quorum_AgrD", "^Nif11$", "PGAP_leader_Nif11", "^Strep_pep$",
        "^PGAP_RaxX_RiPP$", "^PGAP_TglA_fam_RiPP$", "^LxmA-like_leader$",
        "^PGAP_LxmA_leader$", "^PGAP_Amm_Lyn_leader$", "^PGAP_microvirid_RiPP$"
    )
    precursor_pattern <- stringr::regex(
        paste(precursor_terms, collapse = "|"),
        ignore_case = TRUE
    )
    fused_pattern <- stringr::regex("Borosin_clasp", ignore_case = TRUE)
    recognition_terms <- c(
        "^PqqD$", "^PqqD_", "_PqqD$", "_PqqD_", "PqqD_rel", "(?<!daptide_)RRE"
    )
    recognition_pattern <- stringr::regex(
        paste(recognition_terms, collapse = "|"),
        ignore_case = TRUE
    )
    defense_terms <- c(
        "PGAP_lant_immun", "PGAP_lanti_perm", "NisI_immun", "sacti_exp",
        "GggC", "ElxI", "epilancin_ElxI", "immun", "PatC_TenC",
        "patB_acyB_mcaB", "Peptidase_C39", "C39_FapD", "BSH_LcnD", "PedC"
    )
    defense_pattern <- stringr::regex(
        paste(defense_terms, collapse = "|"),
        ignore_case = TRUE
    )
    maturase_terms <- c(
        "^LANC_like$", "Lant_dehydr", "(^|_)(LanB|LanC|LanM|LanKC|LanL)(_|$)",
        "lanti_2_LanM", "lant_syn_", "lanthi_synth", "^Pat[AG]$", "^Pat[AG]_",
        "_Pat[AG]$", "_Pat[AG]_", "protease_PatA", "PatG_C", "PatG_D",
        "ATPgraspMvd", "CP_ATPgrasp", "lasso_peptidase", "lasso_biosyn",
        "thiopep_ocin", "sacti_mat", "rSAM_RiPP_GggB", "rSAM_PoyD",
        "rSAM_skfB", "rSAM_mat_", "geopep_mat_rSAM", "ryptide_rSAM",
        "rSAM_ocin", "^PROCN$", "^PROCT$", "^YcaO$", "S_glycosyl_SunS",
        "daptide_RRE", "^AgrB$", "PGAP_methbact_MbnC", "MbnC-like",
        "TIGR04184", "TIGR04185", "TIGR04445"
    )
    maturase_pattern <- stringr::regex(
        paste(maturase_terms, collapse = "|"),
        ignore_case = TRUE
    )

    is_excluded <- stringr::str_detect(norm_names, excluded_pattern)
    is_prec <- stringr::str_detect(norm_names, precursor_pattern) & !is_excluded
    is_fused <- stringr::str_detect(norm_names, fused_pattern) &
        !is_prec & !is_excluded
    is_recog <- stringr::str_detect(norm_names, recognition_pattern) &
        !stringr::str_detect(norm_names, maturase_pattern) &
        !is_fused & !is_prec & !is_excluded
    is_def <- stringr::str_detect(norm_names, defense_pattern) &
        !is_recog & !is_fused & !is_prec & !is_excluded
    is_mat <- stringr::str_detect(norm_names, maturase_pattern) &
        !is_def & !is_recog & !is_fused & !is_prec & !is_excluded

    list(
        core_maturases = unique_names[is_mat],
        fused_anchors = unique_names[is_fused],
        precursor_domains = unique_names[is_prec],
        recognition_rre = unique_names[is_recog],
        defense_transport = unique_names[is_def]
    )
}

#' Load Bundled Frozen RiPP HMM Role Manifests
#'
#' Loads the curated profile HMM role assignments bundled in
#' \code{inst/extdata/hmm_manifests/}, including canonical maturase anchors,
#' fused self-modifying anchors, precursor peptide HMMs, leader-recognition
#' (RRE/PqqD) domains, defense/transport accessories, the verified
#' \code{HH_YknX} (\code{PF25982.2}) efflux adaptor specification, and
#' non-precursor or competing NRPS/PKS conflict rules.
#'
#' @param manifest_dir Optional directory path containing custom manifest files;
#'     defaults to the bundled \code{extdata/hmm_manifests} directory inside
#'     \code{RiPPcall}.
#'
#' @return A named \code{list} representing the complete HMM manifest, rule
#'     patterns, and deterministic SHA-256 \code{manifest_checksum}.
#' @examples
#' hmm_manifest <- load_default_hmm_manifest()
#' lengths(hmm_manifest[c("core_maturases", "precursor_domains")])
#' @export
load_default_hmm_manifest <- function(manifest_dir = NULL) {
    if (is.null(manifest_dir)) {
        manifest_dir <- system.file(
            "extdata", "hmm_manifests",
            package = "RiPPcall"
        )
    }
    if (!nzchar(manifest_dir) || !dir.exists(manifest_dir)) {
        stop("HMM manifest directory does not exist: ", manifest_dir)
    }

    required_files <- c(
        "core_maturase_hmms.txt",
        "fused_anchor_hmms.txt",
        "precursor_domain_hmms.txt",
        "recognition_rre_hmms.txt",
        "defense_transport_hmms.txt",
        "external_efflux_adaptor_hmms.tsv",
        "domain_role_rules.tsv"
    )
    file_paths <- file.path(manifest_dir, required_files)
    missing_files <- file_paths[!file.exists(file_paths)]
    if (length(missing_files) > 0L) {
        stop(
            "Missing required HMM manifest file(s): ",
            paste(basename(missing_files), collapse = ", ")
        )
    }

    core_maturases <- readr::read_lines(file_paths[1L], progress = FALSE)
    fused_anchors <- readr::read_lines(file_paths[2L], progress = FALSE)
    precursor_domains <- readr::read_lines(file_paths[3L], progress = FALSE)
    recognition_rre <- readr::read_lines(file_paths[4L], progress = FALSE)
    defense_transport <- readr::read_lines(file_paths[5L], progress = FALSE)

    efflux_adaptors <- readr::read_tsv(
        file_paths[6L],
        col_types = readr::cols(
            query_name = readr::col_character(),
            pfam_accession = readr::col_character(),
            min_protein_length_aa = readr::col_integer(),
            max_evalue = readr::col_double(),
            min_hmm_coverage = readr::col_double(),
            assigned_anchor_role = readr::col_character()
        ),
        progress = FALSE
    )
    rule_map <- read_manifest_rule_map(file_paths[7L])

    promoted_leaders <- c(
        split_csv_rule_entry(rule_map[["leader_promotion_duf_lasso"]]),
        split_csv_rule_entry(rule_map[["leader_promotion_duf_bacteriocin"]]),
        split_csv_rule_entry(rule_map[["leader_promotion_bacteriocin_lanti"]])
    )
    all_curated_precursors <- unique(c(precursor_domains, promoted_leaders))

    file_hashes <- vapply(
        file_paths,
        function(single_path) {
            raw_text <- readr::read_file(single_path)
            as.character(openssl::sha256(raw_text))
        },
        character(1L)
    )
    manifest_checksum <- as.character(
        openssl::sha256(paste(file_hashes, collapse = "|"))
    )

    list(
        core_maturases = core_maturases[nzchar(core_maturases)],
        fused_anchors = fused_anchors[nzchar(fused_anchors)],
        precursor_domains = precursor_domains[nzchar(precursor_domains)],
        recognition_rre = recognition_rre[nzchar(recognition_rre)],
        defense_transport = defense_transport[nzchar(defense_transport)],
        accessory_domains = unique(c(
            recognition_rre[nzchar(recognition_rre)],
            defense_transport[nzchar(defense_transport)]
        )),
        efflux_adaptors = efflux_adaptors,
        promoted_leader_duf_lasso = split_csv_rule_entry(
            rule_map[["leader_promotion_duf_lasso"]]
        ),
        promoted_leader_duf_bacteriocin = split_csv_rule_entry(
            rule_map[["leader_promotion_duf_bacteriocin"]]
        ),
        promoted_leader_bacteriocin_lanti = split_csv_rule_entry(
            rule_map[["leader_promotion_bacteriocin_lanti"]]
        ),
        all_curated_precursor_models = all_curated_precursors,
        excluded_duf_models = split_csv_rule_entry(
            rule_map[["excluded_duf_models"]]
        ),
        weak_band_cyanobactin_models = split_csv_rule_entry(
            rule_map[["weak_band_cyanobactin_models"]]
        ),
        wgk_rsam_anchor_models = split_csv_rule_entry(
            rule_map[["wgk_rsam_anchor_models"]]
        ),
        sagd_cyclodehydratase_models = split_csv_rule_entry(
            rule_map[["sagd_cyclodehydratase_models"]]
        ),
        mbnc_methanobactin_models = split_csv_rule_entry(
            rule_map[["mbnc_methanobactin_models"]]
        ),
        cytochrome_p450_short_orf_anchor_regex = rule_map[[
            "cytochrome_p450_short_orf_anchor_regex"
        ]],
        thif_short_orf_anchor_models = split_csv_rule_entry(
            rule_map[["thif_short_orf_anchor_models"]]
        ),
        graspetide_anchor_regex = rule_map[["graspetide_anchor_regex"]],
        lanthipeptide_class34_models = split_csv_rule_entry(
            rule_map[["lanthipeptide_class34_models"]]
        ),
        lanthipeptide_lanc_model = rule_map[["lanthipeptide_lanc_model"]],
        canonical_maturase_cov_regex = rule_map[[
            "canonical_maturase_cov_regex"
        ]],
        sagd_or_p450_anchor_regex = rule_map[["sagd_or_p450_anchor_regex"]],
        canonical_maturase_strict_regex = rule_map[[
            "canonical_maturase_strict_regex"
        ]],
        nrps_pks_scaffold_regex = rule_map[["nrps_pks_scaffold_regex"]],
        dos_scaffold_regex = rule_map[["dos_scaffold_regex"]],
        maturase_competitor_regex = rule_map[["maturase_competitor_regex"]],
        c39_rre_fallback_regex = rule_map[["c39_rre_fallback_regex"]],
        true_precursor_exemption_regex = rule_map[[
            "true_precursor_exemption_regex"
        ]],
        non_precursor_domain_regex = rule_map[["non_precursor_domain_regex"]],
        manifest_checksum = manifest_checksum
    )
}
