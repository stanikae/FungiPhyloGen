process SPADES {
    tag "${meta.id}"
    label 'process_long'

    conda "${params.condaCacheDir}/fpgDenovo"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_scaffolds.fasta"), emit: scaf
    path "${meta.id}_assembly_graph_with_scaffolds.gfa", emit: scaf_gfa
    path "${meta.id}_scaffolds.paths",                   emit: scaf_path
    path "versions.yml",                                 emit: versions

    script:
    def mem_gb        = task.memory ? Math.max(4, task.memory.toGiga() as int) : 8
    def mode_flag     = params.spades_mode == 'careful' ? '--careful' : '--isolate'
    def only_asm_flag = params.spades_only_assembler ? '--only-assembler' : ''
    def k_flag        = params.spades_k ? "-k ${params.spades_k}" : ''
    def runtime_env   = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    spades.py \\
        -o "${meta.id}" \\
        ${mode_flag} \\
        ${only_asm_flag} \\
        ${k_flag} \\
        -1 "${reads[0]}" \\
        -2 "${reads[1]}" \\
        -t ${task.cpus} \\
        -m ${mem_gb} \\
        --cov-cutoff auto

    cp "${meta.id}/scaffolds.fasta" "${meta.id}_scaffolds.fasta"
    cp "${meta.id}/assembly_graph_with_scaffolds.gfa" "${meta.id}_assembly_graph_with_scaffolds.gfa"
    cp "${meta.id}/scaffolds.paths" "${meta.id}_scaffolds.paths"

    rm -rf "${meta.id}/K"* "${meta.id}/corrected" "${meta.id}/tmp" "${meta.id}/misc"

    SPADES_VER=\$( (spades.py --version 2>&1 || true) | awk '{v=\$NF} END {gsub(/^v/, "", v); print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        spades: "\${SPADES_VER}"
    END_VERSIONS
    """
}

process ASSEMBLY_QC {
    tag "assembly_qc"
    label 'process_low'

    conda "${params.condaCacheDir}/fpgDenovo"

    input:
    path scaffolds

    output:
    path "${params.prjName}_assembly_stats.tsv", emit: stats
    path "versions.yml",                         emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    seqfu stats ${scaffolds} > "${params.prjName}_assembly_stats.tsv"

    SEQFU_VER=\$( (seqfu version 2>&1 || true) | awk 'NR==1 {v=\$NF} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        seqfu: "\${SEQFU_VER}"
    END_VERSIONS
    """
}

workflow DENOVO {
    take:
    ch_reads

    main:
    SPADES(ch_reads)
    ASSEMBLY_QC(SPADES.out.scaf.map { _meta, fasta -> fasta }.collect())

    ch_versions = SPADES.out.versions.first().mix(ASSEMBLY_QC.out.versions)

    emit:
    scaf      = SPADES.out.scaf
    scaf_gfa  = SPADES.out.scaf_gfa
    scaf_path = SPADES.out.scaf_path
    stats     = ASSEMBLY_QC.out.stats
    versions  = ch_versions
}
