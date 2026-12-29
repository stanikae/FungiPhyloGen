process RUNIQTREE {
    tag "${params.prjName}"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgPhylogen"

    input:
    path msa

    output:
    path "*.contree",  emit: con
    path "*.treefile", emit: tre
    path "*.iqtree",   emit: iq_log
    path "*.mldist",   emit: mldist
    path "*.bionj",    emit: bionj
    path "*.log",      emit: log
    path "*.gz",       emit: zp
    path "versions.yml", emit: versions

    script:
    def seed_arg    = params.iqtree_seed != null ? "-seed ${params.iqtree_seed}" : ''
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    IQTREE_BIN=\$(command -v iqtree2 || command -v iqtree)

    "\$IQTREE_BIN" -s "$msa" --prefix "${params.prjName}" -T AUTO -m GTR+F+ASC+R4 -o "reference" -B 1000 --threads-max ${task.cpus} ${seed_arg}

    IQ_VER=\$( ("\$IQTREE_BIN" --version 2>&1 || true) | awk '/version/ {for (i=1;i<=NF;i++) if (\$i=="version" && v=="") v=\$(i+1)} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        iqtree: "\${IQ_VER}"
    END_VERSIONS
    """
}

process RUNRAPIDNJ {
    tag "${params.prjName}"
    label 'process_medium'

    conda "${params.condaCacheDir}/fpgPhylogen"

    input:
    path msa

    output:
    path "*.dist", emit: dist
    path "*.nwk",  emit: nwk
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    rapidnj -i fa -c ${task.cpus} -b 1000 -o m -x "${params.prjName}.rapidnj.1000bootstraps.dist" "$msa"
    rapidnj -i fa -c ${task.cpus} -b 1000 -o t -x "${params.prjName}.rapidnj.1000bootstraps.nwk" "$msa"

    RNJ_VER=\$( (rapidnj 2>&1 || true) | awk '{for (i=1;i<=NF;i++) if (\$i ~ /^[0-9]+\\.[0-9]+(\\.[0-9]+)?\$/ && v=="") v=\$i} END {print (v ? v : "2.3.2")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        rapidnj: "\${RNJ_VER}"
    END_VERSIONS
    """
}

process RUNSNPDISTS {
    tag "${params.prjName}"
    label 'process_high'

    conda "${params.condaCacheDir}/fpgPhylogen"

    input:
    path msa

    output:
    path "snpdists/${params.prjName}.snpdist.csv",       emit: dist
    path "snpdists/${params.prjName}.snpdistmolten.csv", emit: molt
    path "versions.yml", emit: versions

    script:
    def runtime_env = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    mkdir -p snpdists

    snp-dists -j ${task.cpus} -c "$msa" > "snpdists/${params.prjName}.snpdist.csv"
    snp-dists -j ${task.cpus} -a -m -c "$msa" > "snpdists/${params.prjName}.snpdistmolten.csv"

    SD_VER=\$( (snp-dists -v 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        snp-dists: "\${SD_VER}"
    END_VERSIONS
    """
}

workflow WFIQTREE {
    take:
    aln

    main:
    RUNIQTREE(aln)
    RUNSNPDISTS(aln)

    ch_versions = RUNIQTREE.out.versions.mix(RUNSNPDISTS.out.versions)

    emit:
    con_tre   = RUNIQTREE.out.con
    iq_tre    = RUNIQTREE.out.tre
    iq_log    = RUNIQTREE.out.iq_log
    iq_mldist = RUNIQTREE.out.mldist
    iq_bionj  = RUNIQTREE.out.bionj
    log_file  = RUNIQTREE.out.log
    snp_dist  = RUNSNPDISTS.out.dist
    snp_molt  = RUNSNPDISTS.out.molt
    versions  = ch_versions
}
