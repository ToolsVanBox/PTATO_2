#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Include modules 
include { PICARD_COLLECTALIGNMENTSUMMARYMETRICS as ALIGN_SUMMARY_METRICS } from '../modules/nf-core/picard/collectalignmentsummarymetrics/main'
include { PICARD_COLLECTWGSMETRICS as COLLECT_WGSMETRICS } from '../modules/nf-core/picard/collectwgsmetrics/main'
include { sortedGroup } from './grouping'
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
        alignment_summary_metrics_files = ALIGN_SUMMARY_METRICS.out.metrics.map { 
            meta, files -> [ meta.run_id, meta.id, files instanceof List ? files[0] : files ] }

        // Collect WGS metrics 
        COLLECT_WGSMETRICS(bams, genome_fasta, genome_fai, [])
        wgs_metrics_files    = COLLECT_WGSMETRICS.out.metrics.map { 
            meta, files -> [ meta.run_id, meta.id, files instanceof List ? files[0] : files ] }

        // PreQCreport 
        ch_paired_metrics = alignment_summary_metrics_files.join(wgs_metrics_files, by: [0, 1])
        ch_grouped_for_qc = ch_paired_metrics
            .groupTuple(by: 0)
            .map { row -> sortedGroup(row, 1, 0) }
            .map { donor_id, sample_ids, insert_files, wgs_files ->
                return [ donor_id, sample_ids, insert_files, wgs_files ]
            }

        QCreport( ch_grouped_for_qc )

        /*
        Do we want to build in the options to provide directories with results  
        */

}
