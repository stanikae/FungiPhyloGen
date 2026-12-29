process GETREPEATS {
    tag "${ref.simpleName}"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgMaskRepeats"

    input:
    path ref

    output:
    path 'out.delta',      emit: delta
    path 'out.coords.tsv', emit: coords_tsv
    path 'versions.yml',   emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    nucmer --coords "$ref" "$ref"
    show-coords -r -T -H out.delta > out.coords.tsv

    MUMMER_VER=\$( (nucmer --version 2>&1 || true) | awk '/version/ {v=\$NF} END {print (v ? v : "3.23")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        mummer: "\${MUMMER_VER}"
    END_VERSIONS
    """
}

process REPEATSBED {
    tag "repeats_bed"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgMaskRepeats"

    input:
    path coords_tsv

    output:
    path 'repeats.bed',  emit: rpts_bed
    path 'versions.yml', emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    awk -F'\\t' 'BEGIN { OFS="\\t" }
        !(\$8 == \$9 && \$1 == \$3 && \$2 == \$4) {
            s = (\$1 < \$2 ? \$1 : \$2) - 1
            e = (\$1 < \$2 ? \$2 : \$1)
            if (s < 0) s = 0
            if (e > s) print \$8, s, e
        }' "$coords_tsv" \\
      | LC_ALL=C sort -k1,1 -k2,2n \\
      > repeats.raw.bed

    if [[ -s repeats.raw.bed ]]; then
        bedtools merge -i repeats.raw.bed > repeats.bed
    else
        : > repeats.bed
    fi

    BT_VER=\$( (bedtools --version 2>&1 || true) | awk 'NR==1 {gsub(/^v/, "", \$2); v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        bedtools: "\${BT_VER}"
    END_VERSIONS
    """
}

process MASKREF {
    tag "${ref.simpleName}"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgMaskRepeats"

    input:
    path ref
    path bed

    output:
    path "${ref.simpleName}_masked.fasta", emit: masked_fa
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    maskFastaFromBed -fi "$ref" -bed "$bed" -fo "${ref.simpleName}_masked.fasta"

    BT_VER=\$( (bedtools --version 2>&1 || true) | awk 'NR==1 {gsub(/^v/, "", \$2); v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        bedtools: "\${BT_VER}"
    END_VERSIONS
    """
}

process INDEXREF {
    tag "${ref.simpleName}"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgAlign"

    input:
    path ref

    output:
    path "bwa", emit: indx
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    mkdir -p bwa
    bwa index -p "bwa/${ref.simpleName}" "$ref"

    BWA_VER=\$( (bwa 2>&1 || true) | awk '/^Version:/ {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        bwa: "\${BWA_VER}"
    END_VERSIONS
    """
}
