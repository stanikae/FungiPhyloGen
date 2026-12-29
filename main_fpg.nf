#!/usr/bin/env nextflow

// Backward-compatible entry point (primary entry point is now main.nf)
include { FUNGIPHYLOGEN } from './workflows/fpg'

workflow {
    FUNGIPHYLOGEN()
}
