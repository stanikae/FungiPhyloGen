include { fqc as FASTQCRAW }               from '../modules/fastqc.nf'
include { fqc as FASTQCCLEAN }             from '../modules/fastqc.nf'
include { mqc as MULTIQCRAW }              from '../modules/multiqc.nf'
include { mqc as MULTIQCCLEAN }            from '../modules/multiqc.nf'
include { trim }                           from '../modules/trimreads.nf'
include { GETREPEATS; REPEATSBED; MASKREF; INDEXREF } from '../modules/indexref.nf'
include { ALIGNBWAMEM; MARKDUPS; SORTMARKED; SAMINDEX; BAM_COVERAGE_QC; AGGREGATE_COVERAGE_QC } from '../modules/bwaAlign.nf'
include { BCFTOOLS }                       from '../modules/callVariants.nf'
include { WFIQTREE; RUNRAPIDNJ }           from '../modules/phyloTrees.nf'
include { WFANNOTATESNP }                  from '../modules/annotate.nf'
include { TARGETED_AMR }                   from '../modules/targetedAmr.nf'
include { CAURIS_CLADE_ASSIGN }            from '../modules/caurisClades.nf'
include { DENOVO }                         from '../modules/denovo.nf'
include { COLLECT_VERSIONS }               from '../modules/versions.nf'
include { FINAL_REPORT }                   from '../modules/report.nf'

def resolveGitCommit(repoDir) {
    if (workflow.commitId) {
        return workflow.commitId
    }
    try {
        def proc = ['git', '-C', repoDir.toString(), 'rev-parse', 'HEAD'].execute()
        proc.waitFor()
        if (proc.exitValue() == 0) {
            def sha = proc.text.trim()
            if (sha) return sha
        }
    } catch (_ignored) {
    }
    return 'unknown'
}

workflow FUNGIPHYLOGEN {

    // 1. Dynamic filter profile & parameter validation
    def active_filter = params.filters[params.filter_profile]
    if (!active_filter) {
        error """
        ================================================================
        CRITICAL ERROR: Invalid Filter Profile '${params.filter_profile}'
        ================================================================
        Available Profiles:
          - ${params.filters.keySet().join('\n          - ')}
        """.stripIndent()
    }

    if (!(params.amr_cauris_ref_version in ['v2', 'v3'])) {
        error "Invalid --amr_cauris_ref_version '${params.amr_cauris_ref_version}'. Allowed values: 'v2', 'v3'."
    }

    if (!(params.spades_mode in ['isolate', 'careful'])) {
        error "Invalid --spades_mode '${params.spades_mode}'. Allowed values: 'isolate', 'careful'."
    }

    if (!params.samplesheet) {
        error "Input samplesheet not specified. Provide --samplesheet <file.csv>"
    }

    def refseq_file = file(params.refseq, checkIfExists: true)
    def gbk_file    = file(params.gbk, checkIfExists: true)
    def sheet_file  = file(params.samplesheet, checkIfExists: true)
    def git_commit  = resolveGitCommit(projectDir)

    // Fail-fast samplesheet header and duplicate-ID validation
    def sheet_lines = sheet_file.readLines().findAll { line -> line.trim() }
    if (sheet_lines.size() < 2) {
        error "Samplesheet '${params.samplesheet}' must contain a header and at least one sample row."
    }
    def header_cols = sheet_lines[0].split(',').collect { col -> col.trim() }
    if (header_cols != ['sampleID', 'read1', 'read2']) {
        error "Invalid samplesheet header '${sheet_lines[0]}'. Expected exact header: sampleID,read1,read2"
    }
    def seen_ids = [:]
    sheet_lines.drop(1).eachWithIndex { line, idx ->
        def cols = line.split(',', -1).collect { col -> col.trim() }
        if (cols.size() != 3 || !cols[0] || !cols[1] || !cols[2]) {
            error "Samplesheet row ${idx + 2} is malformed or has empty fields: '${line}'"
        }
        if (cols[0] == 'reference') {
            error "Samplesheet row ${idx + 2}: sampleID 'reference' is reserved."
        }
        if (seen_ids.containsKey(cols[0])) {
            error "Samplesheet row ${idx + 2}: duplicate sampleID '${cols[0]}'."
        }
        seen_ids[cols[0]] = true
    }

    def cauris_profiles = ['cauris', 'cauris_small', 'cauris_batch', 'cauris_all']

    log.info """
    =========================================
    FungiPhyloGen ${workflow.manifest.version}
    =========================================
    Project        : ${params.prjName}
    Git Commit     : ${git_commit}
    Profile        : ${workflow.profile}
    Samplesheet    : ${params.samplesheet} (${seen_ids.size()} samples)
    RefSeq         : ${refseq_file}
    GBK            : ${gbk_file}
    Ploidy         : ${params.ploidy}
    Filter Profile : ${params.filter_profile}
    Filter Logic   : ${active_filter}
    Run AMR Report : ${params.run_amr} (C. auris ref map: ${params.amr_cauris_ref_version})
    Run De Novo    : ${params.run_denovo} (SPAdes mode: ${params.spades_mode})
    Clade Controls : ${params.cauris_clade_controls ?: 'not provided (skipped)'}
    Results Dir    : ${params.resultsDir}
    Config         : ${workflow.configFiles}
    =========================================
    """.stripIndent()

    // 2. Build input read channel
    def ch_input_reads = channel
        .fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true, sep: ',')
        .map { row ->
            def meta = [id: row.sampleID.trim()]
            def reads = [
                file(row.read1.trim(), checkIfExists: true),
                file(row.read2.trim(), checkIfExists: true)
            ]
            return tuple(meta, reads)
        }

    def ch_versions = channel.empty()

    // Optional FastQC custom lists ([] = Nextflow empty optional path)
    def ch_cont = channel.value(params.fastqc_contaminants ? file(params.fastqc_contaminants, checkIfExists: true) : [])
    def ch_adp  = channel.value(params.fastqc_adapters     ? file(params.fastqc_adapters, checkIfExists: true)     : [])

    // 3. Reference preparation
    GETREPEATS(refseq_file)
    REPEATSBED(GETREPEATS.out.coords_tsv)
    MASKREF(refseq_file, REPEATSBED.out.rpts_bed)
    def ch_ref_masked = MASKREF.out.masked_fa
    INDEXREF(ch_ref_masked)
    def ch_ref_index = INDEXREF.out.indx

    ch_versions = ch_versions
        .mix(GETREPEATS.out.versions)
        .mix(REPEATSBED.out.versions)
        .mix(MASKREF.out.versions)
        .mix(INDEXREF.out.versions)

    // 4. Conditional read trimming & QC
    def ch_reads_for_alignment
    if (params.skip_trimming) {
        log.info "Skipping read trimming (--skip_trimming true)."
        ch_reads_for_alignment = ch_input_reads
    } else {
        FASTQCRAW(ch_input_reads, ch_cont, ch_adp)
        MULTIQCRAW(FASTQCRAW.out.zip.collect(), "${params.prjName}_raw")

        trim(ch_input_reads)
        ch_reads_for_alignment = trim.out.rds

        FASTQCCLEAN(ch_reads_for_alignment, ch_cont, ch_adp)
        MULTIQCCLEAN(FASTQCCLEAN.out.zip.collect(), "${params.prjName}_clean")

        ch_versions = ch_versions
            .mix(FASTQCRAW.out.versions.first())
            .mix(MULTIQCRAW.out.versions)
            .mix(trim.out.versions.first())
            .mix(FASTQCCLEAN.out.versions.first())
            .mix(MULTIQCCLEAN.out.versions)
    }

    // 5. Alignment & coverage QC
    ALIGNBWAMEM(ch_ref_index, ch_reads_for_alignment)
    MARKDUPS(ALIGNBWAMEM.out.aln_bam)
    SORTMARKED(MARKDUPS.out.marked)
    SAMINDEX(SORTMARKED.out.sorted)

    def ch_indexed_bam = SORTMARKED.out.sorted.join(SAMINDEX.out.bai)
    BAM_COVERAGE_QC(ch_indexed_bam)
    AGGREGATE_COVERAGE_QC(BAM_COVERAGE_QC.out.qc.collect())

    ch_versions = ch_versions
        .mix(ALIGNBWAMEM.out.versions.first())
        .mix(MARKDUPS.out.versions.first())
        .mix(SORTMARKED.out.versions.first())
        .mix(SAMINDEX.out.versions.first())
        .mix(BAM_COVERAGE_QC.out.versions.first())

    // 6. Variant calling, filtering & canonical SNP alignment
    BCFTOOLS(
        ch_indexed_bam,
        ch_ref_masked,
        active_filter,
        file("${projectDir}/scripts/fpg_vcf_to_snp_alignment.py", checkIfExists: true),
        file("${projectDir}/VERSION", checkIfExists: true),
        git_commit
    )
    ch_versions = ch_versions.mix(BCFTOOLS.out.versions)

    // 7. Phylogeny
    WFIQTREE(BCFTOOLS.out.msa_snp)
    RUNRAPIDNJ(BCFTOOLS.out.msa_snp)
    ch_versions = ch_versions
        .mix(WFIQTREE.out.versions)
        .mix(RUNRAPIDNJ.out.versions)

    // 8. SNP annotation & species-agnostic targeted AMR reporting
    WFANNOTATESNP(BCFTOOLS.out.pass_vcf, refseq_file, gbk_file)
    ch_versions = ch_versions.mix(WFANNOTATESNP.out.versions)

    def ch_amr_mutations = channel.value([])
    def ch_amr_matrix    = channel.value([])
    def ch_amr_manifest  = channel.value([])
    if (params.run_amr) {
        def default_cauris_map = file(
            "${projectDir}/assets/amr/cauris_b8441_${params.amr_cauris_ref_version}_genes.tsv",
            checkIfExists: true
        )
        def resolved_amr_map = params.amr_gene_map
            ? file(params.amr_gene_map, checkIfExists: true)
            : (params.filter_profile in cauris_profiles ? default_cauris_map : null)
        def resolved_amr_list = params.amr_gene_list
            ? file(params.amr_gene_list, checkIfExists: true)
            : null
        def resolved_amr_cat = params.amr_catalogue
            ? file(params.amr_catalogue, checkIfExists: true)
            : null

        if (resolved_amr_map || resolved_amr_list) {
            TARGETED_AMR(
                WFANNOTATESNP.out.eff,
                file("${projectDir}/scripts/fpg_targeted_amr.py", checkIfExists: true),
                resolved_amr_map  ? channel.value(resolved_amr_map)  : channel.value([]),
                resolved_amr_list ? channel.value(resolved_amr_list) : channel.value([]),
                resolved_amr_cat  ? channel.value(resolved_amr_cat)  : channel.value([])
            )
            ch_amr_mutations = TARGETED_AMR.out.mutations
            ch_amr_matrix    = TARGETED_AMR.out.matrix
            ch_amr_manifest  = TARGETED_AMR.out.manifest
            ch_versions = ch_versions.mix(TARGETED_AMR.out.versions)
        } else {
            log.info "Skipping TARGETED_AMR for profile '${params.filter_profile}': pass --amr_gene_list <locus_tags.txt> and/or --amr_gene_map <genes.tsv> to enable species-specific AMR screening."
        }
    }

    // 9. Optional provisional C. auris clade assignment
    def ch_clades_tsv     = channel.value([])
    def ch_clade_manifest = channel.value([])
    if (params.filter_profile in cauris_profiles) {
        if (params.cauris_clade_controls) {
            CAURIS_CLADE_ASSIGN(
                BCFTOOLS.out.snp_distances,
                BCFTOOLS.out.snp_comparable_sites,
                BCFTOOLS.out.snp_manifest,
                file(params.cauris_clade_controls, checkIfExists: true),
                file("${projectDir}/scripts/fpg_cauris_clades.py", checkIfExists: true),
                params.filter_profile,
                active_filter
            )
            ch_clades_tsv     = CAURIS_CLADE_ASSIGN.out.tsv
            ch_clade_manifest = CAURIS_CLADE_ASSIGN.out.manifest
            ch_versions = ch_versions.mix(CAURIS_CLADE_ASSIGN.out.versions)
        } else {
            log.warn "Skipping CAURIS_CLADE_ASSIGN: --cauris_clade_controls not provided."
        }
    } else if (params.cauris_clade_controls) {
        log.warn "Ignoring --cauris_clade_controls because filter_profile '${params.filter_profile}' is not a C. auris profile."
    }

    // 10. Optional de novo genome assembly
    if (params.run_denovo) {
        DENOVO(ch_reads_for_alignment)
        ch_versions = ch_versions.mix(DENOVO.out.versions)
    }

    // 11. Aggregate complete tool versions & run provenance manifest
    COLLECT_VERSIONS(
        ch_versions.collect(),
        file("${projectDir}/scripts/fpg_collect_provenance.py", checkIfExists: true),
        file("${projectDir}/VERSION", checkIfExists: true),
        refseq_file,
        gbk_file,
        git_commit,
        active_filter
    )

    // 12. Self-contained HTML run summary report
    FINAL_REPORT(
        file("${projectDir}/scripts/fpg_generate_report.py", checkIfExists: true),
        AGGREGATE_COVERAGE_QC.out.summary,
        BCFTOOLS.out.snp_alignment_qc,
        BCFTOOLS.out.snp_distances,
        BCFTOOLS.out.snp_manifest,
        WFIQTREE.out.con_tre,
        COLLECT_VERSIONS.out.tsv,
        COLLECT_VERSIONS.out.json,
        ch_amr_mutations,
        ch_amr_matrix,
        ch_amr_manifest,
        ch_clades_tsv,
        ch_clade_manifest
    )
}
