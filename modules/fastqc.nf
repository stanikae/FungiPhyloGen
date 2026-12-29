process fqc {
    tag "${meta.id}"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgtrimReads"

    input:
    tuple val(meta), path(reads)
    path contaminants
    path adapters

    output:
    path "*.html", emit: html
    path "*.zip",  emit: zip
    path "versions.yml", emit: versions

    script:
    def cont_arg    = contaminants ? "--contaminants \"${contaminants}\"" : ''
    def adp_arg     = adapters ? "--adapters \"${adapters}\"" : ''
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    fastqc \\
        --outdir . \\
        ${cont_arg} \\
        ${adp_arg} \\
        --threads ${task.cpus} \\
        ${reads}

    FASTQC_VER=\$( (fastqc --version 2>&1 || true) | awk '{gsub(/^FastQC v/, ""); v=\$1} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        fastqc: "\${FASTQC_VER}"
    END_VERSIONS
    """
}
