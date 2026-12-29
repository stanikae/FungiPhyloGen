#!/usr/bin/env nextflow
nextflow.enable.dsl=2

process GETREPEATS {
    tag "${ref.simpleName}"
    conda "$params.cacheDir/fpgMaskRepeats"
    label 'process_medium'

    input:
    path ref

    output:
    path('out.delta'), emit: delta
    path('out.coords'), emit: coord

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    nucmer --coords "$ref" "$ref"
    """
}

process REPEATSBED {
    tag "repeats_bed"
    conda "$params.cacheDir/fpgMaskRepeats"
    label 'process_medium'

    input:
    path repeats

    output:
    path('repeats.bed'), emit: rpts_bed

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    show-coords -r -T -H "$repeats" \\
      | awk -F'\\t' 'BEGIN { OFS="\\t" }
          !(\$8 == \$9 && \$1 == \$3 && \$2 == \$4) {
              s = (\$1 < \$2 ? \$1 : \$2) - 1
              e = (\$1 < \$2 ? \$2 : \$1)
              if (s < 0) s = 0
              if (e > s) print \$8, s, e
          }' \\
      | LC_ALL=C sort -k1,1 -k2,2n \\
      > repeats.raw.bed

    if [[ -s repeats.raw.bed ]]; then
        bedtools merge -i repeats.raw.bed > repeats.bed
    else
        : > repeats.bed
    fi
    """
}

process MASKREF {
    tag "${ref.simpleName}"
    conda "$params.cacheDir/fpgMaskRepeats"
    label 'process_medium'

    publishDir "$params.refMasked", mode: 'copy'

    input:
    path ref
    path bed

    output:
    path("${ref.simpleName}_masked.fasta"), emit: masked_fa

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    maskFastaFromBed -fi "$ref" -bed "$bed" -fo "${ref.simpleName}_masked.fasta"
    """
}

process INDEXREF {
    tag "${ref.simpleName}"
    conda "$params.cacheDir/fpgAlign"
    label 'process_medium'

    publishDir "$params.refIndex", mode: 'copy'

    input:
    path ref

    output:
    path("bwa"), emit: indx

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    mkdir -p bwa
    bwa index -p "bwa/${ref.simpleName}" "$ref"
    """
}
