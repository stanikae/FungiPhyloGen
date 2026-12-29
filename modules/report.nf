process FINAL_REPORT {
    tag "${params.prjName}"
    label 'process_low'

    conda "${params.condaCacheDir}/fpgVcf2FastaEnv"

    input:
    path report_script, stageAs: 'fpg_generate_report.py'
    path coverage_qc
    path alignment_qc
    path distances_tsv
    path snp_manifest
    path treefile
    path versions_tsv
    path provenance_json
    path amr_mutations
    path amr_matrix
    path amr_manifest
    path clades_tsv
    path clade_manifest

    output:
    path "${params.prjName}_fpg_report.html", emit: html
    path "versions.yml",                      emit: versions

    script:
    def tree_arg    = treefile      ? "--treefile \"${treefile}\"" : ''
    def amr_args    = amr_mutations ? "--amr-mutations \"${amr_mutations}\" --amr-matrix \"${amr_matrix}\" --amr-manifest \"${amr_manifest}\"" : ''
    def clade_args  = clades_tsv    ? "--clades-tsv \"${clades_tsv}\" --clade-manifest \"${clade_manifest}\"" : ''
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    python3 fpg_generate_report.py \\
        --project-name "${params.prjName}" \\
        --output "${params.prjName}_fpg_report.html" \\
        --profile "${workflow.profile}" \\
        --filter-profile "${params.filter_profile}" \\
        --ploidy "${params.ploidy}" \\
        --coverage-qc "${coverage_qc}" \\
        --alignment-qc "${alignment_qc}" \\
        --distances-tsv "${distances_tsv}" \\
        --snp-manifest "${snp_manifest}" \\
        --versions-tsv "${versions_tsv}" \\
        --provenance-json "${provenance_json}" \\
        ${tree_arg} \\
        ${amr_args} \\
        ${clade_args}

    PY_VER=\$( (python3 --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    REP_VER=\$(awk -F'"' '/^VERSION =/ {v=\$2} END {print (v ? v : "unknown")}' fpg_generate_report.py)
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        python: "\${PY_VER}"
        fpg_generate_report: "\${REP_VER}"
    END_VERSIONS
    """
}
