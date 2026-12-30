process CAURIS_CLADE_ASSIGN {
    tag "${filter_profile}"
    label 'process_low'

    conda "${params.condaCacheDir}/fpgVcf2FastaEnv"

    input:
    path distances
    path comparable
    path manifest
    path controls, stageAs: 'clade_controls.tsv'
    path classifier, stageAs: 'fpg_cauris_clades.py'
    val filter_profile
    val effective_filter

    output:
    path "${params.prjName}_cauris_clades.tsv",           emit: tsv
    path "${params.prjName}_cauris_clades_manifest.json", emit: manifest
    path "versions.yml",                                  emit: versions

    script:
    def escaped_filter = effective_filter.replace("'", "'\"'\"'")
    def runtime_env    = (workflow.containerEngine && task.container) ? "${workflow.containerEngine}:${task.container}" : (task.conda ? "conda:${task.conda}" : "host")
    """
    #!/usr/bin/env bash
    set -euo pipefail

    python3 fpg_cauris_clades.py \\
        --distances "${distances}" \\
        --comparable "${comparable}" \\
        --manifest "${manifest}" \\
        --controls clade_controls.tsv \\
        --profile "${filter_profile}" \\
        --min-comparable-fraction "${params.min_comparable_fraction}" \\
        --effective-filter '${escaped_filter}' \\
        --output-prefix "${params.prjName}_cauris_clades"

    PY_VER=\$( (python3 --version 2>&1 || true) | awk 'NR==1 {v=\$2} END {print (v ? v : "unknown")}' )
    CLADE_VER=\$(awk -F'"' '/^VERSION =/ {v=\$2} END {print (v ? v : "unknown")}' fpg_cauris_clades.py)
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        _runtime: "${runtime_env}"
        python: "\${PY_VER}"
        fpg_cauris_clades: "\${CLADE_VER}"
    END_VERSIONS
    """
}
