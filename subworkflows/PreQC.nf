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
        
        // PreQCreport 
        ch_insert_prepared = ALIGN_SUMMARY_METRICS.out.metrics.map { meta, files -> [ meta.run_id, meta.id, files instanceof List ? files[0] : files ] }
        ch_wgs_prepared    = COLLECT_WGSMETRICS.out.metrics.map         { meta, files -> [ meta.run_id, meta.id, files instanceof List ? files[0] : files ] }

        ch_paired_metrics = ch_insert_prepared.join(ch_wgs_prepared, by: [0, 1])

        ch_grouped_for_qc = ch_paired_metrics
            .groupTuple(by: 0)
            .map { donor_id, sample_ids, insert_files, wgs_files ->
                return [ donor_id, sample_ids, insert_files, wgs_files ]
            }

        ch_grouped_for_qc.view()
        QCreport( ch_grouped_for_qc )


        /*
        Do we want to build in the options to provide directories with results  
        */

}
