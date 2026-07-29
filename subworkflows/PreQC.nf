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
        alignment_summary_metrics_files = ALIGN_SUMMARY_METRICS.out.metrics
            .map { meta, file -> [ [meta.run_id, meta.id], meta, file ] }

        // Collect WGS metrics 
        COLLECT_WGSMETRICS(bams, genome_fasta, genome_fai, [])
        wgs_metrics_files = COLLECT_WGSMETRICS.out.metrics
            .map { meta, file -> [ [meta.run_id, meta.id], meta, file ] }

        // PreQC report 
        align_grouped = ALIGN_SUMMARY_METRICS.out.metrics
            .map { meta, file -> [ [meta.run_id, meta.id], meta, file ] }
            .groupTuple(by: 0) // Groups files for the same id/run_id combination
            .map { key, metas, files -> [ key, metas[0], files ] } // Keep one metadata map, list of files

        collect_grouped = COLLECT_WGSMETRICS.out.metrics
            .map { meta, file -> [ [meta.run_id, meta.id], meta, file ] }
            .groupTuple(by: 0)
            .map { key, metas, files -> [ key, metas[0], files ] }

        input_qc_report = align_grouped.join(collect_grouped, by: 0)
            .map { _key, meta, align_files, collect_files ->
                [ meta.run_id, meta.id, align_files, collect_files ]
            }
        /*
        input_qc_report = alignment_summary_metrics_files
            .join(wgs_metrics_files, by: 0)
            .map { _key, meta1, align_file, _meta2, collect_file -> 
                return [ meta1, align_file, collect_file ] 
            }
        */
        //ALIGN_SUMMARY_METRICS.out.metrics.view()
        //COLLECT_WGSMETRICS.out.metrics.view()
        input_qc_report.view()
        QCreport( input_qc_report )


        /*
        Do we want to build in the options to provide directories with results  
        */

}
