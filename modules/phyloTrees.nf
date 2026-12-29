#!/usr/bin/env nextflow
nextflow.enable.dsl=2

process RUNIQTREE {
    label 'process_high'

    conda "$params.cacheDir/fpgPhylogen"
    publishDir "$params.iq", mode: 'copy'

    input:
    path(msa)

    output:
    path("*.contree"), emit: con
    path("*.treefile"), emit: tre
    path("*.iqtree"), emit: iq_log
    path("*.mldist"), emit: mldist
    path("*.bionj"), emit: bionj
    path("*.log"), emit: log
    path("*.gz"), emit: zp

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    pfx=\$(basename "$projectDir")

    iqtree -s "$msa" --prefix "\$pfx" -T AUTO -m GTR+F+ASC+R4 -o "reference" -B 1000 --threads-max ${task.cpus}
    """
}

process RUNRAPIDNJ {
    label 'process_medium'

    conda "$params.cacheDir/fpgPhylogen"
    publishDir "$params.nj", mode: 'copy'

    input:
    path(msa)

    output:
    path("*.dist"), emit: dist
    path("*.nwk"), emit: nwk

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    rapidnj -i fa -c ${task.cpus} -b 1000 -o m -x rapid.nj.1000bootstraps.dist "$msa"
    rapidnj -i fa -c ${task.cpus} -b 1000 -o t -x rapid.nj.1000bootstraps.nwk "$msa"
    """
}

process RUNSNPDISTS {
    label 'process_high'

    conda "$params.cacheDir/fpgPhylogen"
    publishDir "$params.dist", mode: 'copy'

    input:
    path msa

    output:
    path("snpdists/*snpdist.csv"), emit: dist
    path("snpdists/*.snpdistmolten.csv"), emit: molt

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    mkdir -p snpdists

    pfx=\$(basename "$projectDir")

    snp-dists \
        -j ${task.cpus} \
        -c \
        "$msa" \
        > "snpdists/\${pfx}.snpdist.csv"

    snp-dists \
        -j ${task.cpus} \
        -a \
        -m \
        -c \
        "$msa" \
        > "snpdists/\${pfx}.snpdistmolten.csv"

    for file in \
        "snpdists/\${pfx}.snpdist.csv" \
        "snpdists/\${pfx}.snpdistmolten.csv"
    do
        if [[ -s "\$file" ]]; then
            sed -i.bak 's/_sorted_marked\\.bam//g' "\$file"
            rm -f "\${file}.bak"
        fi
    done
    """
}

workflow WFIQTREE {
    take:
    aln

    main:
    RUNIQTREE(aln)
    RUNSNPDISTS(aln)

    emit:
    con_tre   = RUNIQTREE.out.con
    iq_tre    = RUNIQTREE.out.tre
    iq_log    = RUNIQTREE.out.iq_log
    iq_mldist = RUNIQTREE.out.mldist
    iq_bionj  = RUNIQTREE.out.bionj
    log_file  = RUNIQTREE.out.log
    snp_dist  = RUNSNPDISTS.out.dist
    snp_molt  = RUNSNPDISTS.out.molt
}
