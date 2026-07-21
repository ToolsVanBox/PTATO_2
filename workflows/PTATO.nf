#!/usr/bin/env nextflow

nextflow.enable.dsl=2

// Include modules 
include { samplesheetToList } from 'plugin/nf-schema'


workflow PTATO {
    // Input parsing 
    // Create input channel from samplesheet
    ch_input = channel.fromList(samplesheetToList(params.input, "assets/schema_input.json"))
    ch_input.view()

    // QC 
    // - callable loci
    // - wgsmetrics 

    // Variant calling 

    // Filter variants 

    // CNV calling 

    // SV calling 

    // PostQC 
}