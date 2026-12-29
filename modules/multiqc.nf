process mqc {
    tag "${prefix}"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgtrimReads"

    input:
    path multiqc_files
    val prefix

    output:
    path "*.html", emit: report
    path "*_data", emit: data, optional: true
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    multiqc . \\
        --force \\
        --no-data-dir \\
        --filename "${prefix}_multiqc_report.html"

    MQC_VER=\$( (multiqc --version 2>&1 || true) | awk '{v=\$NF} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        multiqc: "\${MQC_VER}"
    END_VERSIONS
    """
}
