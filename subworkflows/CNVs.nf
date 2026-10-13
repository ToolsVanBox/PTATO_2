#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Include modules 
include { CountBamLinesApplication } from '../modules/local/CNV/countbamlinesapplication/main'
include { FilterCobalt } from '../modules/local/CNV/filtercobalt/main'

workflow CNVs {
    take: 
        bams
        _germline_vcfs   // not used yet (BAF filtering, phase D)
        genome_fasta
        genome_fai
        genome_dict
    main:

        normal_bams = bams
          .filter { meta, _bam, _bai -> meta.sample_type == "normal" }
          .map { meta, bam, bai -> [ meta.run_id, meta, bam, bai ] } // Using run_id as donor_id example

        tumor_bams = bams
          .filter { meta, _bam, _bai -> meta.sample_type == "tumor" }
          .map { meta, bam, bai -> [ meta.run_id, meta, bam, bai ] }
        
        // Prepare input for cobalt, order is important 
        input_cobalt = normal_bams
            .combine( tumor_bams, by: 0 ) 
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

        // Count the number of reads to prepare for CNA analysis 
        def gc_profile = file( params.cobalt.gc_profile, checkIfExists: true )
        CountBamLinesApplication( input_cobalt, genome_fasta, genome_fai, genome_dict, gc_profile )

        // Filter results from cobalt 
        def _centromeres = file( params.svs.centromeres, checkIfExists: true )
        def _cytoband = file( params.svs.cytoband, checkIfExists: true )
        def _cobalt_pon = file( params.cobalt.pon, checkIfExists: true )
        //Something seems wrong with the script
        //FilterCobalt( CountBamLinesApplication.out.cobalt_ratio_file, centromeres, cytoband, cobalt_pon )

        // Filter BAF 
}
