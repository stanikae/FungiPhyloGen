#!/usr/bin/env nextflow

include { FUNGIPHYLOGEN } from './workflows/fpg'

workflow {
    FUNGIPHYLOGEN()
}
