#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Include modules 

workflow PreQC {
    take: 
        bams
        genome_fasta
        genome_fai
        genome_dict

    main:
        bams.view()
        // Collect Alignment Summary Metrics

        // Collect WGS metrics 

        // PreQC report 

}