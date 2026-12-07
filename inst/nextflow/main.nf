nextflow.enable.dsl = 2

process PRODIGAL_CALL_ORFS {
    tag "${genome_id}"

    input:
    tuple val(genome_id), path(fasta_file)

    output:
    tuple val(genome_id), path(fasta_file), path("${genome_id}.gff"), path("${genome_id}.faa")

    script:
    """
    prodigal \\
        -i "${fasta_file}" \\
        -o "${genome_id}.gff" \\
        -f gff \\
        -a "${genome_id}.faa" \\
        -p "${params.prodigal_mode}" \\
        -q
    """

    stub:
    """
    touch "${genome_id}.gff" "${genome_id}.faa"
    """
}

process HMMSCAN_DOMAINS {
    tag "${genome_id}"

    input:
    tuple val(genome_id), path(fasta_file), path(gff_file), path(faa_file)
    path hmm_db_dir
    val hmm_model_name

    output:
    tuple val(genome_id), path(fasta_file), path(gff_file), path(faa_file), path("${genome_id}_domtblout.txt")

    script:
    """
    if [ -n "${hmm_model_name}" ] && [ -e "${hmm_db_dir}/${hmm_model_name}" ]; then
        hmm_model_path="${hmm_db_dir}/${hmm_model_name}"
    else
        hmm_model_path="\$(find -L "${hmm_db_dir}" -maxdepth 2 -name '*.hmm' | sort | head -n 1)"
    fi
    hmmscan \\
        --cpu ${task.cpus} \\
        --domtblout "${genome_id}_domtblout.txt" \\
        --noali \\
        "\${hmm_model_path}" \\
        "${faa_file}" > /dev/null
    """

    stub:
    """
    touch "${genome_id}_domtblout.txt"
    """
}

process RIPPCALL_CALL_LOCI {
    tag "chunk_${chunk_index}"

    input:
    tuple val(chunk_index), path(input_files)
    path runner_script

    output:
    path "chunk_out_${chunk_index}/high_confidence_precursors.csv", emit: high_conf_csv
    path "chunk_out_${chunk_index}/exploratory_hypotheses.csv", emit: exploratory_csv
    path "chunk_out_${chunk_index}/coordinated_multi_precursor_operons.csv", emit: operons_csv
    path "chunk_out_${chunk_index}/call_summary.tsv", emit: summary_tsv

    script:
    def skip_flag = params.skip_short_orf_scanners ? "--skip_short_orf_scanners" : ""
    def strict_flag = params.strict_all_three_nulls_only ? "--strict_all_three_nulls_only" : ""
    """
    mkdir -p stage_fa stage_gff stage_faa stage_dom
    for entry in *.fa *.fna *.fasta; do
        [ -e "\${entry}" ] && ln -sf "../\${entry}" "stage_fa/\${entry}"
    done
    for entry in *.gff; do
        [ -e "\${entry}" ] && ln -sf "../\${entry}" "stage_gff/\${entry}"
    done
    for entry in *.faa; do
        [ -e "\${entry}" ] && ln -sf "../\${entry}" "stage_faa/\${entry}"
    done
    for entry in *_domtblout.txt; do
        [ -e "\${entry}" ] && ln -sf "../\${entry}" "stage_dom/\${entry}"
    done

    Rscript "${runner_script}" \\
        --fasta_dir stage_fa \\
        --gff_dir stage_gff \\
        --faa_dir stage_faa \\
        --domtblout_dir stage_dom \\
        --output_dir "chunk_out_${chunk_index}" \\
        --workers ${task.cpus} \\
        --write_qs2 FALSE \\
        ${skip_flag} \\
        ${strict_flag}
    """

    stub:
    """
    mkdir -p "chunk_out_${chunk_index}"
    touch "chunk_out_${chunk_index}/high_confidence_precursors.csv"
    touch "chunk_out_${chunk_index}/exploratory_hypotheses.csv"
    touch "chunk_out_${chunk_index}/coordinated_multi_precursor_operons.csv"
    touch "chunk_out_${chunk_index}/call_summary.tsv"
    """
}

process AGGREGATE_RIPPCALL_TABLES {
    publishDir "${params.output_dir}", mode: "copy"

    input:
    path high_conf_files, stageAs: "high_confidence_precursors_*.csv"
    path exploratory_files, stageAs: "exploratory_hypotheses_*.csv"
    path operon_files, stageAs: "coordinated_multi_precursor_operons_*.csv"
    path summary_files, stageAs: "call_summary_*.tsv"

    output:
    path "high_confidence_precursors.csv"
    path "exploratory_hypotheses.csv"
    path "coordinated_multi_precursor_operons.csv"
    path "call_summary.tsv"

    script:
    """
    Rscript -e '
    merge_delimited <- function(file_pattern, writer_fn, out_file) {
        files <- sort(list.files(".", pattern = file_pattern, full.names = TRUE))
        tables <- lapply(files, function(fp) {
            col_spec <- readr::cols(.default = readr::col_character())
            if (grepl("\\\\.tsv\$", fp)) {
                readr::read_tsv(fp, col_types = col_spec, show_col_types = FALSE)
            } else {
                readr::read_csv(fp, col_types = col_spec, show_col_types = FALSE)
            }
        })
        non_empty <- Filter(function(tbl) nrow(tbl) > 0L, tables)
        merged <- if (length(non_empty) > 0L) {
            dplyr::bind_rows(non_empty)
        } else if (length(tables) > 0L) {
            tables[[1L]]
        } else {
            data.frame()
        }
        writer_fn(merged, out_file)
    }
    merge_delimited("high_confidence_precursors.*\\\\.csv\$", readr::write_csv, "high_confidence_precursors.csv")
    merge_delimited("exploratory_hypotheses.*\\\\.csv\$", readr::write_csv, "exploratory_hypotheses.csv")
    merge_delimited("coordinated_multi_precursor_operons.*\\\\.csv\$", readr::write_csv, "coordinated_multi_precursor_operons.csv")
    merge_delimited("call_summary.*\\\\.tsv\$", readr::write_tsv, "call_summary.tsv")
    '
    """

    stub:
    """
    touch high_confidence_precursors.csv exploratory_hypotheses.csv coordinated_multi_precursor_operons.csv call_summary.tsv
    """
}

workflow {
    if (!params.hmm_db) {
        error "Missing required parameter: --hmm_db (path to pressed HMMER database or directory)."
    }

    fasta_ch = Channel
        .fromPath(params.fasta_glob, checkIfExists: true)
        .map { fasta_path ->
            def genome_id = fasta_path.name.replaceAll(/\.(fa|fna|fasta)$/, "")
            tuple(genome_id, fasta_path)
        }

    hmm_db_file = file(params.hmm_db)
    hmm_db_val = hmm_db_file.isDirectory() ? hmm_db_file : hmm_db_file.parent
    hmm_model_name = hmm_db_file.isDirectory() ? "" : hmm_db_file.name
    runner_script = file("${projectDir}/../scripts/run_rippcall.R")

    orfs_ch = PRODIGAL_CALL_ORFS(fasta_ch)
    domains_ch = HMMSCAN_DOMAINS(orfs_ch, hmm_db_val, hmm_model_name)

    chunked_ch = domains_ch
        .collate(params.chunk_size)
        .toList()
        .flatMap { chunk_list ->
            def indexed_chunks = []
            chunk_list.eachWithIndex { genome_tuples, idx ->
                def staged = genome_tuples.collectMany { g_tup -> g_tup[1..4] }
                indexed_chunks << tuple(idx + 1, staged)
            }
            return indexed_chunks
        }

    called_ch = RIPPCALL_CALL_LOCI(chunked_ch, runner_script)

    AGGREGATE_RIPPCALL_TABLES(
        called_ch.high_conf_csv.collect(),
        called_ch.exploratory_csv.collect(),
        called_ch.operons_csv.collect(),
        called_ch.summary_tsv.collect()
    )
}
