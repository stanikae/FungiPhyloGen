process trimReads {
    tag "${meta.id}"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgtrimReads"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_{1,2}.trimmed.fq.gz"), emit: rds
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    trim_galore -q 30 \\
        --length 50 --trim-n -o "." --gzip \\
        --cores ${task.cpus} --paired "${reads[0]}" "${reads[1]}" \\
        --no_report_file --basename "${meta.id}"

    mv "${meta.id}_val_1.fq.gz" "${meta.id}_1.trimmed.fq.gz"
    mv "${meta.id}_val_2.fq.gz" "${meta.id}_2.trimmed.fq.gz"

    TG_VER=\$( (trim_galore --version 2>&1 || true) | awk '/version/ {v=\$2} END {print (v ? v : "unknown")}' )
    CUT_VER=\$( (cutadapt --version 2>&1 || true) | awk 'NR==1 {v=\$1} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        trim_galore: "\${TG_VER}"
        cutadapt: "\${CUT_VER}"
    END_VERSIONS
    """
}

workflow trim {
    take:
    ch_input

    main:
    trimReads(ch_input)

    emit:
    rds      = trimReads.out.rds
    versions = trimReads.out.versions
}
