#!/usr/bin/env nextflow
nextflow.enable.dsl=2

process ALIGNBWAMEM {
    tag "${meta.id}"
    label 'process_high'

    conda "$params.cacheDir/fpgAlign"
    publishDir "$params.bwaMem", mode: 'symlink'

    input:
    path bwa_index
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("bwa/${meta.id}.bam"), emit: aln_bam

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    mkdir -p bwa

    INDEX_BWT=\$(find -L "${bwa_index}" -maxdepth 1 -name "*.bwt" | head -n 1)
    if [[ -z "\$INDEX_BWT" ]]; then
        echo "ERROR: No BWA index (.bwt) found in staged directory: ${bwa_index}" >&2
        exit 1
    fi
    INDEX_PREFIX="\${INDEX_BWT%.bwt}"

    bwa mem -M -t ${task.cpus} \\
        -R "@RG\\tID:${meta.id}\\tSM:${meta.id}\\tLB:${meta.id}\\tPL:ILLUMINA" \\
        "\$INDEX_PREFIX" \\
        "${reads[0]}" "${reads[1]}" \\
      | samtools sort --threads ${task.cpus} --output-fmt BAM -o "bwa/${meta.id}.bam" -
    """
}

process MARKDUPS {
    tag "${meta.id}"
    label 'process_high'

    conda "$params.cacheDir/fpgAlign"
    publishDir "$params.bwaMem", mode: 'symlink'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}_marked.bam"), emit: marked
    path("${meta.id}_metrics.txt"), emit: dups_metric

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    picard MarkDuplicates \\
        --INPUT "$bam" \\
        --OUTPUT "${meta.id}_marked.bam" \\
        --METRICS_FILE "${meta.id}_metrics.txt" \\
        --ASSUME_SORTED true \\
        --VALIDATION_STRINGENCY SILENT
    """
}

process SORTMARKED {
    tag "${meta.id}"
    label 'process_high'

    conda "$params.cacheDir/fpgAlign"
    publishDir "$params.bwaMem", mode: 'symlink'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}_sorted_marked.bam"), emit: sorted

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    samtools sort --threads ${task.cpus} --output-fmt BAM -o "${meta.id}_sorted_marked.bam" "$bam"
    """
}

process SAMINDEX {
    tag "${meta.id}"
    label 'process_high'

    conda "$params.cacheDir/fpgAlign"
    publishDir "$params.bwaMem", mode: 'symlink'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}_sorted_marked.bam.bai"), emit: bai

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    samtools index -@ ${task.cpus} "$bam" "${meta.id}_sorted_marked.bam.bai"
    """
}

process BAM_COVERAGE_QC {
    tag "${meta.id}"
    label 'process_low'

    conda "$params.cacheDir/fpgAlign"
    publishDir "$params.covQcOut", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    path("${meta.id}_coverage_qc.tsv"), emit: qc

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    FLAGSTAT=\$(samtools flagstat -@ ${task.cpus} "$bam" | awk '
        NR==1 { total=\$1 }
        /^[0-9]+ \\+ [0-9]+ mapped \\(/ { mapped=\$1 }
        END {
            if (mapped == "") mapped = 0
            pct = (total > 0) ? (100.0 * mapped / total) : 0
            printf "%d\\t%d\\t%.2f", total, mapped, pct
        }')

    DEPTH_STATS=\$(samtools depth -aa "$bam" | awk '
        BEGIN { total=0; sum_dp=0; ge1=0; ge5=0; ge10=0 }
        {
            total++
            sum_dp += \$3
            if (\$3 >= 1)  ge1++
            if (\$3 >= 5)  ge5++
            if (\$3 >= 10) ge10++
        }
        END {
            mean_dp = (total > 0) ? (sum_dp / total) : 0
            b1  = (total > 0) ? (100.0 * ge1  / total) : 0
            b5  = (total > 0) ? (100.0 * ge5  / total) : 0
            b10 = (total > 0) ? (100.0 * ge10 / total) : 0
            printf "%d\\t%.2f\\t%d\\t%.2f\\t%d\\t%.2f\\t%d\\t%.2f", total, mean_dp, ge1, b1, ge5, b5, ge10, b10
        }')

    {
        printf "sampleID\\ttotal_reads\\tmapped_reads\\tmapped_pct\\treference_bp\\tmean_depth_x\\tbases_ge_1x\\tbreadth_ge_1x_pct\\tbases_ge_5x\\tbreadth_ge_5x_pct\\tbases_ge_10x\\tbreadth_ge_10x_pct\\n"
        printf "%s\\t%s\\t%s\\n" "${meta.id}" "\$FLAGSTAT" "\$DEPTH_STATS"
    } > "${meta.id}_coverage_qc.tsv"
    """
}

process AGGREGATE_COVERAGE_QC {
    tag "coverage_summary"
    label 'process_low'

    conda "$params.cacheDir/fpgAlign"
    publishDir "$params.covQcOut", mode: 'copy'

    input:
    path qc_files

    output:
    path("${params.prjName}_alignment_coverage_qc.tsv"), emit: summary

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    first_file=\$(ls -1 *_coverage_qc.tsv | head -n 1)
    head -n 1 "\$first_file" > "${params.prjName}_alignment_coverage_qc.tsv"
    for f in *_coverage_qc.tsv; do
        tail -n +2 "\$f"
    done | LC_ALL=C sort -k1,1 >> "${params.prjName}_alignment_coverage_qc.tsv"
    """
}
