process RUNSNPEFF {
    tag "snpeff"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgCallVariants"

    input:
    path vcf
    path ref
    path gbk

    output:
    path "snpeff/snpeff_ann.vcf", emit: ann
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    mkdir -p snpeff/ref/genomes/ref

    SNPEFF_BIN=\$(command -v snpEff)
    SNPEFF_PREFIX=\$(cd "\$(dirname "\$SNPEFF_BIN")/.." && pwd)
    CONFIG_SRC=\$(find "\$SNPEFF_PREFIX/share" -name "snpEff.config" 2>/dev/null | awk 'NR==1 {v=\$0} END {print v}')

    cp "$ref" snpeff/ref/genomes/ref/ref.fa
    cp "$gbk" snpeff/ref/genomes/ref/genes.gbk

    if [[ -n "\$CONFIG_SRC" && -f "\$CONFIG_SRC" ]]; then
        cp "\$CONFIG_SRC" snpeff/ref/snpEff.config
    else
        printf "data.dir = ./genomes\\n" > snpeff/ref/snpEff.config
    fi

    if [[ "$vcf" == *.gz ]]; then
        gzip -dc "$vcf" > snpeff/ref/fpg.vcf
    else
        cp "$vcf" snpeff/ref/fpg.vcf
    fi

    printf "\\nref.genome : FPG Reference\\n" >> snpeff/ref/snpEff.config

    (
        cd snpeff/ref
        snpEff build -genbank -dataDir genomes -c snpEff.config ref
        snpEff ann ref \\
            -noLog -nodownload -onlyProtein \\
            -dataDir genomes \\
            -c snpEff.config \\
            fpg.vcf > ../snpeff_ann.vcf
    )

    SNPEFF_VER=\$( (snpEff -version 2>&1 || true) | awk '/SnpEff/ {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        snpeff: "\${SNPEFF_VER}"
    END_VERSIONS
    """
}

workflow WFANNOTATESNP {
    take:
    ch_vcf
    ch_ref
    ch_gbk

    main:
    RUNSNPEFF(ch_vcf, ch_ref, ch_gbk)

    emit:
    eff      = RUNSNPEFF.out.ann
    versions = RUNSNPEFF.out.versions
}
