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
        // 1. Structure the Insert Size channel: [ donor_id, sample_id, insert_file ]
        ch_insert_prepared = ALIGN_SUMMARY_METRICS.out.metrics.map { meta, files ->
            // Nextflow wraps single files in lists sometimes; flatten or grab first if it's a single file
            def file = files instanceof List ? files[0] : files
            return [ meta.run_id, meta.id, file ]
        }

        // 2. Structure the WGS channel: [ donor_id, sample_id, wgs_file ]
        ch_wgs_prepared = COLLECT_WGSMETRICS.out.metrics.map { meta, files ->
            def file = files instanceof List ? files[0] : files
            return [ meta.run_id, meta.id, file ]
        }

        // 3. Join them by BOTH donor_id and sample_id so the metrics stay paired per sample
        ch_paired_metrics = ch_insert_prepared.join(ch_wgs_prepared, by: [0, 1])
        // Channel output now looks like: [ donor_id, sample_id, insert_file, wgs_file ]

        // 4. Group by donor_id to collect all samples together
        ch_grouped_for_qc = ch_paired_metrics
            .groupBy { it[0] } // Group by donor_id
            .map { donor_id, items ->
                // items is a list of arrays: [ [donor_id, sample_id, insert, wgs], [donor_id, sample_id, insert, wgs], ... ]
                def sample_ids = items.collect { it[1] }
                def insert_files = items.collect { it[2] }
                def wgs_files = items.collect { it[3] }
                
                return [ donor_id, sample_ids, insert_files, wgs_files ]
            }

        //ALIGN_SUMMARY_METRICS.out.metrics.view()
        //COLLECT_WGSMETRICS.out.metrics.view()
        ch_grouped_for_qc.view()
        QCreport( ch_grouped_for_qc )


        /*
        Do we want to build in the options to provide directories with results  
        */

}
