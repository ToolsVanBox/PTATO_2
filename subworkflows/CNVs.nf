#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Include modules 
include { CountBamLinesApplication } from '../modules/local/CNV/countbamlinesapplication/main'

workflow CNVs {
    take: 
        bams
        _germline_vcfs   // not used: the caller reads the germline VCF after phasing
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

    emit:
        // [ donor_id, cell, <cell>.cobalt.ratio.tsv ] for the copy-number caller (subworkflows/short_variants.nf)
        cobalt = CountBamLinesApplication.out.cobalt_ratio_file
            .map { donor_id, _normal_id, tumor_id, ratio -> [ donor_id, tumor_id, ratio ] }
}
