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
include { COLLECT_VERSIONS }               from '../modules/versions.nf'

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

    // 1. Dynamic filter profile validation (evaluated after CLI overrides)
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
    def ch_ref_masked = MASKREF.out.masked_fa.first()
    INDEXREF(ch_ref_masked)
    def ch_ref_index = INDEXREF.out.indx.first()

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

    // 8. SNP annotation
    WFANNOTATESNP(BCFTOOLS.out.pass_vcf, refseq_file, gbk_file)
    ch_versions = ch_versions.mix(WFANNOTATESNP.out.versions)

    // 9. Aggregate complete tool versions & run provenance manifest
    COLLECT_VERSIONS(
        ch_versions.collect(),
        file("${projectDir}/scripts/fpg_collect_provenance.py", checkIfExists: true),
        file("${projectDir}/VERSION", checkIfExists: true),
        refseq_file,
        gbk_file,
        git_commit,
        active_filter
    )
}
