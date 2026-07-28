#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Include modules 
include { PICARD_COLLECTWGSMETRICS as COLLECT_WGSMETRICS } from '../modules/nf-core/picard/collectwgsmetrics/main'
include { PICARD_COLLECTALIGNMENTSUMMARYMETRICS as ALIGN_SUMMARY_METRICS } from '../modules/nf-core/picard/collectalignmentsummarymetrics/main'


workflow PreQC {
    take: 
        bams
        genome_fasta
        genome_fai
        genome_dict

    main:
        // Collect Alignment Summary Metrics
        ch_bam = bams.map{meta, bam, _bai -> 
            return [ meta, bam ]
            }
        ALIGN_SUMMARY_METRICS(ch_bam, genome_fasta)
        //CollectAlignmentSummaryMetrics( input_casm, genome_fasta, genome_fai, genome_dict )

        // Collect WGS metrics 

        // PreQC report 



        /*
        Do we want to build in the options to provide directories with results  
        */

}
