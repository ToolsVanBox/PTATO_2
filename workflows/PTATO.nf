#!/usr/bin/env nextflow

nextflow.enable.dsl=2

// Include modules and subworkflows 
include { samplesheetToList } from 'plugin/nf-schema'
include { PreQC } from '../subworkflows/PreQC.nf'


workflow PTATO {
    // Create input channel from samplesheet
    ch_input = channel.fromList(samplesheetToList(params.input, "assets/schema_input.json"))
    ch_input_bams = ch_input
        .filter { meta, _file, _file_index -> meta.file_type == "bam" }
        .map { meta, bam, bai -> 
            return [ meta + [ run_id: params.run_id ], bam, bai ]
        }
    ch_input_bams.view()

    ch_input_vcf = ch_input
        .filter { meta, _file, _file_index -> meta.file_type == "vcf" }
        .map { meta, vcf, tbi -> 
            return [ meta + [ run_id: params.run_id ], vcf, tbi ]
        }
    ch_input_vcf.view()

    // Define local variables 
    /*def fasta = file( params.genome_fasta, checkIfExists: true )
    def fai = file( params.genome_fai, checkIfExists: true )
    def dict = file( params.genome_dict, checkIfExists: true )
    // Create channels 
    ch_fasta = channel.value( fasta )
        .map{ genome_fasta -> [ [ id:'fasta' ], genome_fasta ] }
    ch_fai = channel.value( fai )
        .map{ genome_fai -> [ [ id:'fai' ], genome_fai ] }
    ch_dict = channel.value( dict )
        .map{ genome_dict -> [ [ id:'dict'], genome_dict ] }
    */
      

    // Quality control before the real pipeline starts  
    //PreQC( input_bams, ch_fasta, ch_fai, ch_dict )

    // Variant calling 

    // Filter variants 

    // CNV calling 

    // SV calling 

    // PostQC 
}