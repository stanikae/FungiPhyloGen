process COLLECT_VERSIONS {
    tag "provenance"
    label 'process_low'

    conda "${params.condaCacheDir}/fpgVcf2FastaEnv"

    input:
    path version_files, stageAs: 'versions_*.yml'
    path provenance_script
    path version_file
    path refseq
    path gbk
    val git_commit
    val active_filter

    output:
    path "software_versions.yml",      emit: yml
    path "tool_versions_manifest.tsv", emit: tsv
    path "run_provenance.json",        emit: json

    script:
    def escaped_filter = active_filter.replace("'", "'\"'\"'")
    def engine = workflow.containerEngine ?: 'none'
    """
    #!/usr/bin/env bash
    set -euo pipefail

    python3 "${provenance_script}" \\
        --version-files versions_*.yml \\
        --output-dir . \\
        --pipeline-version-file "${version_file}" \\
        --git-commit "${git_commit}" \\
        --nextflow-version "${workflow.nextflow.version}" \\
        --execution-profile "${workflow.profile}" \\
        --container-engine "${engine}" \\
        --project-name "${params.prjName}" \\
        --filter-profile "${params.filter_profile}" \\
        --effective-filter '${escaped_filter}' \\
        --ploidy "${params.ploidy}" \\
        --refseq "${refseq}" \\
        --gbk "${gbk}"
    """
}
