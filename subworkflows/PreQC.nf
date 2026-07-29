#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Include modules 
include { PICARD_COLLECTALIGNMENTSUMMARYMETRICS as ALIGN_SUMMARY_METRICS } from '../modules/nf-core/picard/collectalignmentsummarymetrics/main'
include { PICARD_COLLECTWGSMETRICS as COLLECT_WGSMETRICS } from '../modules/nf-core/picard/collectwgsmetrics/main'
include { QCreport } from '../modules/local/QC/preqcreport/main'


workflow PreQC {
    take: 
        bams
        genome_fasta
        genome_fai

    main:
        // Collect Alignment Summary Metrics
        ch_bam = bams.map{meta, bam, _bai -> 
            return [ meta, bam ]
            }
        ALIGN_SUMMARY_METRICS(ch_bam, genome_fasta)

        // Collect WGS metrics 
        COLLECT_WGSMETRICS(bams, genome_fasta, genome_fai, [])

        // PreQC report 
        input_qc_report = ALIGN_SUMMARY_METRICS.out.metrics
            .combine( COLLECT_WGSMETRICS.out.metrics, by: [0,1] )
            .groupTuple( by: [0] )
        ALIGN_SUMMARY_METRICS.out.metrics.view()
        COLLECT_WGSMETRICS.out.metrics.view()
        input_qc_report.view()
        QCreport( input_qc_report )


        /*
        Do we want to build in the options to provide directories with results  
        */

}
