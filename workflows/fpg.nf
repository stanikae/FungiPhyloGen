#!/usr/bin/env nextflow
nextflow.enable.dsl=2

include { fqc as FASTQCRAW } from '../modules/fastqc.nf' addParams(fqcOut: "$params.resultsDir/fqc_raw")
include { trimReads as TRIMREADS } from '../modules/trimreads.nf'
include { fqc as FASTQCCLEAN } from '../modules/fastqc.nf' addParams(fqcOut: "$params.resultsDir/fqc_clean")
include { mqc as MULTIQCRAW } from '../modules/multiqc.nf' addParams(mqcOut: "$params.resultsDir/multiqc/raw", fileN: "${params.prjName}_raw")
include { mqc as MULTIQCCLEAN } from '../modules/multiqc.nf' addParams(mqcOut: "$params.resultsDir/multiqc/clean", fileN: "${params.prjName}_clean")
include { GETREPEATS } from '../modules/indexref.nf'
include { REPEATSBED } from '../modules/indexref.nf'
include { MASKREF } from '../modules/indexref.nf' addParams(refMasked: "$params.resultsDir/masked")
include { INDEXREF } from '../modules/indexref.nf' addParams(refIndex: "$params.resultsDir/index")
include { ALIGNBWAMEM } from '../modules/bwaAlign.nf' addParams(bwaMem: "$params.resultsDir/align")
include { MARKDUPS } from '../modules/bwaAlign.nf' addParams(bwaMem: "$params.resultsDir/align")
include { SORTMARKED } from '../modules/bwaAlign.nf' addParams(bwaMem: "$params.resultsDir/align")
include { SAMINDEX } from '../modules/bwaAlign.nf' addParams(bwaMem: "$params.resultsDir/align")
include { BAM_COVERAGE_QC } from '../modules/bwaAlign.nf' addParams(covQcOut: "$params.resultsDir/qc/alignment_coverage")
include { AGGREGATE_COVERAGE_QC } from '../modules/bwaAlign.nf' addParams(covQcOut: "$params.resultsDir/qc/alignment_coverage")
include { RUNRAPIDNJ } from '../modules/phyloTrees.nf' addParams(nj: "$params.resultsDir/rapidnj")

include { trim } from '../modules/trimreads.nf'
include { BCFTOOLS } from '../modules/callVariants.nf'
include { WFIQTREE } from '../modules/phyloTrees.nf'
include { WFANNOTATESNP } from '../modules/annotate.nf'

workflow FUNGIPHYLOGEN {

    if (!params.samplesheet) {
        exit 1, "Input samplesheet not specified. Please provide a path using --samplesheet <file.csv>"
    }

    Channel
        .fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true, sep: ',')
        .map { row ->
            if (!row.sampleID || !row.read1 || !row.read2) {
                log.warn "Skipping invalid row (missing columns): $row"
                return null
            }
            if (row.read1 == "" || row.read2 == "") {
                log.warn "Skipping row with empty paths: $row"
                return null
            }
            def meta = [id: row.sampleID.trim()]
            def reads = [
                file(row.read1.trim(), checkIfExists: true),
                file(row.read2.trim(), checkIfExists: true)
            ]
            return [meta, reads]
        }
        .filter { it != null }
        .set { ch_input_reads }

    // --- REFERENCE PREPARATION ---
    GETREPEATS(file(params.refseq, checkIfExists: true))
    REPEATSBED(GETREPEATS.out.delta)
    MASKREF(file(params.refseq, checkIfExists: true), REPEATSBED.out.rpts_bed)
    ch_ref_masked = MASKREF.out.masked_fa.first()
    INDEXREF(ch_ref_masked)
    ch_ref_index = INDEXREF.out.indx.first()

    // --- CONDITIONAL READ TRIMMING ---
    if (params.skip_trimming) {
        log.info "Skipping read trimming as requested by --skip_trimming."
        ch_reads_for_alignment = ch_input_reads
    } else {
        log.info "Trimming raw reads."
        FASTQCRAW(file(params.FASTQC_CONTAMINANTS), file(params.FASTQC_ADAPTERS), ch_input_reads)
        MULTIQCRAW(FASTQCRAW.out.zip.collect())

        trim(ch_input_reads)
        ch_reads_for_alignment = trim.out.rds

        FASTQCCLEAN(file(params.FASTQC_CONTAMINANTS), file(params.FASTQC_ADAPTERS), ch_reads_for_alignment)
        MULTIQCCLEAN(FASTQCCLEAN.out.zip.collect())
    }

    // --- ALIGNMENT & COVERAGE QC ---
    ALIGNBWAMEM(ch_ref_index, ch_reads_for_alignment)
    MARKDUPS(ALIGNBWAMEM.out.aln_bam)
    SORTMARKED(MARKDUPS.out.marked)
    SAMINDEX(SORTMARKED.out.sorted)

    ch_indexed_bam = SORTMARKED.out.sorted.join(SAMINDEX.out.bai)
    BAM_COVERAGE_QC(ch_indexed_bam)
    AGGREGATE_COVERAGE_QC(BAM_COVERAGE_QC.out.qc.collect())

    // --- VARIANT CALLING, FILTERING & CONVERSION ---
    BCFTOOLS(ch_indexed_bam, ch_ref_masked)

    // --- PHYLOGENY ---
    WFIQTREE(BCFTOOLS.out.msa_snp)
    RUNRAPIDNJ(BCFTOOLS.out.msa_snp)

    // --- SNP ANNOTATION ---
    WFANNOTATESNP(BCFTOOLS.out.pass_vcf, file(params.refseq, checkIfExists: true), file(params.gbk, checkIfExists: true))
}
