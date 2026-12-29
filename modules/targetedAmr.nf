process TARGETED_AMR {
    tag "${params.prjName}"
    label 'process_low'

    conda "${params.condaCacheDir}/fpgVcf2FastaEnv"

    input:
    path ann_vcf
    path amr_script
    path gene_map
    path gene_list
    path catalogue

    output:
    path "${params.prjName}_amr_mutations.tsv",     emit: mutations
    path "${params.prjName}_amr_sample_matrix.tsv", emit: matrix
    path "${params.prjName}_amr_manifest.json",     emit: manifest
    path "versions.yml",                            emit: versions

    script:
    def map_arg     = gene_map  ? "--gene-map \"${gene_map}\""   : ''
    def list_arg    = gene_list ? "--gene-list \"${gene_list}\"" : ''
    def cat_arg     = catalogue ? "--catalogue \"${catalogue}\"" : ''
    def eff_arg     = params.amr_effects ? "--effects \"${params.amr_effects}\"" : ''
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    python3 "${amr_script}" \\
        --vcf "${ann_vcf}" \\
        --output-prefix "${params.prjName}" \\
        ${map_arg} \\
        ${list_arg} \\
        ${cat_arg} \\
        ${eff_arg}

    PY_VER=\$( (python3 --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    AMR_VER=\$(awk -F'"' '/^VERSION =/ {v=\$2} END {print (v ? v : "unknown")}' "${amr_script}")
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        python: "\${PY_VER}"
        fpg_targeted_amr: "\${AMR_VER}"
    END_VERSIONS
    """
}
