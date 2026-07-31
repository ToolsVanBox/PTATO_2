#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Include modules 
include { CountBamLinesApplication } from '../modules/local/CNV/countbamlinesapplication/main'

workflow CNVs {
    take: 
        bams
        germline_vcfs
        genome_fasta
        genome_fai
        genome_dict
    main:
        bams.view()

        normal_bams = bams.filter { 
            meta, _bam, _bai -> meta.sample_type == "normal" }
            .map { meta, bam, bai -> [ meta.id, meta, bam, bai ] }
        tumor_bams = bams.filter { 
            meta, _bam, _bai -> meta.sample_type == "tumor" }
            .map { meta, bam, bai -> [ meta.id, meta, bam, bai ] }

        // Prepare input for cobalt, order is important 
        input_cobalt = normal_bams
            combine( tumor_bams, by: 0 ) 
            .map { donor_id, normal_meta, normal_bam, normal_bai, tumor_meta, tumor_bam, tumor_bai ->
                [ 
                    donor_id, 
                    normal_meta.id, // normal_sample_id
                    normal_bam, 
                    normal_bai, 
                    tumor_meta.id,  // tumor_sample_id
                    tumor_bam, 
                    tumor_bai 
                ]
            }
        input_cobalt.view()

        // Count the number of reads to prepare for CNA analysis 
        def gc_profile = file( params.cobalt.gc_profile, checkIfExists: true )
        CountBamLinesApplication( input_cobalt, genome_fasta, genome_fai, genome_dict, gc_profile )
}