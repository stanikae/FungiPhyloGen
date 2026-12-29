#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// --- MODULE: VARIANT CALLING ---

process CALLVARIANTS {
    tag "${meta.id}"
    publishDir "$params.bcftl/raw_per_sample", mode: 'symlink'

    conda "$params.cacheDir/fpgCallVariants"
    label 'process_high'

    input:
    tuple val(meta), path(bam), path(bai)
    path ref

    output:
    tuple val(meta), path("${meta.id}.raw.bcf"), emit: bcf
    tuple val(meta), path("${meta.id}.raw.bcf.csi"), emit: bcf_idx

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    bcftools mpileup \\
        --threads ${task.cpus} \\
        -a AD,DP,SP,ADF,ADR \\
        -Q 30 \\
        -f "$ref" \\
        "$bam" \\
        -Ou | \\
    bcftools call \\
        --threads ${task.cpus} \\
        -a GQ \\
        --ploidy $params.ploidy \\
        -m \\
        -Ob \\
        -o "${meta.id}.raw.bcf"

    bcftools index --threads ${task.cpus} "${meta.id}.raw.bcf"
    """
}

process FILTERSAMPLE {
    tag "${meta.id}"
    publishDir "$params.bcftl/filtered_per_sample", mode: 'symlink'

    conda "$params.cacheDir/fpgCallVariants"
    label 'process_high'

    input:
    tuple val(meta), path(bcf), path(bcf_idx)

    output:
    path("${meta.id}.filtered.bcf"), emit: smpl_filt
    path("${meta.id}.filtered.bcf.csi"), emit: smpl_idx

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    bcftools filter \\
        --threads ${task.cpus} \\
        -i 'TYPE="snp" && QUAL>=20 && INFO/DP>=5' \\
        -Ob \\
        -o "${meta.id}.filtered.bcf" \\
        "$bcf"

    bcftools index --threads ${task.cpus} "${meta.id}.filtered.bcf"
    """
}

process BCFMERGE {
    tag "merge"
    publishDir "$params.bcftl/merged", mode: 'symlink'

    conda "$params.cacheDir/fpgCallVariants"
    label 'process_high'

    input:
    path bcf
    path idx

    output:
    path "merged.bcf", emit: mge
    path "merged.bcf.csi", emit: mge_idx

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    bcftools merge \\
        --threads ${task.cpus} \\
        -0 \\
        ${bcf} \\
        -Ob \\
        -o merged.bcf

    bcftools index --threads ${task.cpus} merged.bcf
    """
}

process REHEADERVCF {
    tag "reheader"
    publishDir "$params.bcftl/reheadered", mode: 'symlink'

    conda "$params.cacheDir/fpgCallVariants"
    label 'process_high'

    input:
    path bcf
    path idx

    output:
    path "reheadered.bcf", emit: reh_bcf
    path "reheadered.bcf.csi", emit: reh_idx

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    bcftools query -l "${bcf}" \\
      | awk '{
          old=\$1
          n=\$1
          sub(/.*\\//, "", n)
          sub(/_sorted_marked\\.bam\$/, "", n)
          sub(/\\.bam\$/, "", n)
          sub(/\\.filtered\$/, "", n)
          print old "\\t" n
        }' > reheader.txt

    if [[ \$(cut -f2 reheader.txt | sort -u | wc -l) -ne \$(wc -l < reheader.txt) ]]; then
        echo "ERROR: Duplicate sample names detected after header normalization:" >&2
        cat reheader.txt >&2
        exit 1
    fi

    bcftools reheader \\
        -s reheader.txt \\
        -o reheadered.bcf \\
        "${bcf}"

    bcftools index --threads ${task.cpus} reheadered.bcf
    """
}

process BCFNORM {
    tag "normalize"
    publishDir "$params.bcftl/normalized", mode: 'copy'

    conda "$params.cacheDir/fpgCallVariants"
    label 'process_high'

    input:
    path bcf
    path idx
    path ref

    output:
    path "normalized.bcf", emit: bcf_norm
    path "normalized.bcf.csi", emit: idx_norm
    path "norm.log", emit: log_norm

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    bcftools norm \\
        -m -any \\
        --threads ${task.cpus} \\
        -f "$ref" \\
        "$bcf" \\
        -Ou \\
        2> norm.log \\
    | bcftools +fill-tags \\
        -Ob \\
        -o normalized.bcf \\
        -- \\
        -t AC,AN,AF

    bcftools index \\
        --threads ${task.cpus} \\
        normalized.bcf
    """
}

process SOFTFILTERVCF {
    tag "soft_filter"
    publishDir "$params.bcftl/soft_filtered", mode: 'copy'

    conda "$params.cacheDir/fpgCallVariants"
    label 'process_high'

    input:
    path bcf
    path idx

    output:
    path "soft_filtered.bcf", emit: bcf_filt
    path "soft_filtered.bcf.csi", emit: idx_filt

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    bcftools filter \\
        --threads ${task.cpus} \\
        -s FAIL \\
        -e '${params.active_filter}' \\
        -Ob \\
        -o soft_filtered.bcf \\
        "$bcf"

    bcftools index \\
        --threads ${task.cpus} \\
        soft_filtered.bcf
    """
}

process FILTERVCF {
    tag "extract_pass"
    publishDir "$params.bcftl/final_vcf", mode: 'copy'

    conda "$params.cacheDir/fpgCallVariants"
    label 'process_high'

    input:
    path bcf
    path idx

    output:
    path "final.pass.bcf", emit: bcf_pass, optional: true
    path "final.pass.bcf.csi", emit: idx_pass, optional: true
    path "final.pass.vcf.gz", emit: vcf_pass, optional: true
    path "final.pass.vcf.gz.tbi", emit: tbi_pass, optional: true

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    bcftools view --threads ${task.cpus} -f 'PASS' -Ob -o tmp.pass.bcf "$bcf"

    N_VARIANTS=\$(bcftools view -H tmp.pass.bcf | wc -l)

    if [ "\$N_VARIANTS" -gt 0 ]; then
        mv tmp.pass.bcf final.pass.bcf
        bcftools index final.pass.bcf

        bcftools view -Oz -o final.pass.vcf.gz final.pass.bcf
        bcftools index -t final.pass.vcf.gz
    fi
    """
}

process VCFSNPS2FASTA {
    tag "vcf_to_fasta"
    publishDir "$params.bcftl/msa", mode: 'copy'

    conda "$params.cacheDir/fpgVcf2FastaEnv"
    label 'process_medium'

    input:
    path vcf

    output:
    path "fpg_snp_aln.fa", emit: snp_msa
    path "fpg_snp_sites.tsv", emit: sites
    path "fpg_snp_alignment_qc.tsv", emit: alignment_qc
    path "fpg_snp_distances.tsv", emit: distances
    path "fpg_snp_comparable_sites.tsv", emit: comparable_sites
    path "fpg_snp_manifest.json", emit: manifest

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    GIT_COMMIT=\$(git -C "$projectDir" rev-parse HEAD 2>/dev/null || printf 'unknown')

    python "$projectDir/scripts/fpg_vcf_to_snp_alignment.py" \\
        --vcf "$vcf" \\
        --output-prefix fpg_snp \\
        --pipeline-version-file "$projectDir/VERSION" \\
        --git-commit "\$GIT_COMMIT"
    """
}

workflow BCFTOOLS {
    take:
    ch_bam_indexed
    ch_ref

    main:
    CALLVARIANTS(ch_bam_indexed, ch_ref)
    FILTERSAMPLE(CALLVARIANTS.out.bcf.join(CALLVARIANTS.out.bcf_idx))

    smpl_filt_ch = FILTERSAMPLE.out.smpl_filt.collect()
    smpl_idx_ch  = FILTERSAMPLE.out.smpl_idx.collect()
    BCFMERGE(smpl_filt_ch, smpl_idx_ch)

    REHEADERVCF(BCFMERGE.out.mge, BCFMERGE.out.mge_idx)
    BCFNORM(REHEADERVCF.out.reh_bcf, REHEADERVCF.out.reh_idx, ch_ref)
    SOFTFILTERVCF(BCFNORM.out.bcf_norm, BCFNORM.out.idx_norm)
    FILTERVCF(SOFTFILTERVCF.out.bcf_filt, SOFTFILTERVCF.out.idx_filt)
    VCFSNPS2FASTA(FILTERVCF.out.vcf_pass)

    emit:
    pass_vcf             = FILTERVCF.out.vcf_pass
    msa_snp              = VCFSNPS2FASTA.out.snp_msa
    snp_sites            = VCFSNPS2FASTA.out.sites
    snp_alignment_qc     = VCFSNPS2FASTA.out.alignment_qc
    snp_distances        = VCFSNPS2FASTA.out.distances
    snp_comparable_sites = VCFSNPS2FASTA.out.comparable_sites
    snp_manifest         = VCFSNPS2FASTA.out.manifest
}
