#!/usr/bin/env nextflow

nextflow.enable.dsl=2

// Include modules and subworkflows 
include { samplesheetToList } from 'plugin/nf-schema'
include { PreQC } from '../subworkflows/PreQC.nf'
include { ShortVariants } from '../subworkflows/short_variants.nf'
include { CNVs } from '../subworkflows/CNVs.nf'


workflow PTATO {
    // Create input channel from samplesheet
    ch_input = channel.fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
    // Split the input into branches, based upon the file_type 
    ch_branched_inputs = ch_input.branch {
        // 'it' represents the whole tuple [meta, file, file_index]
        // it[0] is the 'meta' map
        bam: it[0].file_type == "bam"
        vcf: it[0].file_type == "vcf"
    }

    // Now map your run_id and rename your variables cleanly!
    ch_input_bams = ch_branched_inputs.bam
        .map { meta, bam, bai -> 
            return [ meta + [ run_id: params.run_id ], bam, bai ]
        }
    ch_input_vcf = ch_branched_inputs.vcf
        .map { meta, vcf, tbi -> 
            return [ meta + [ run_id: params.run_id ], vcf, tbi ]
        }

    // Define local variables 
    def fasta = file( params.genome_fasta, checkIfExists: true )
    def fai = file( params.genome_fai, checkIfExists: true )
    def dict = file( params.genome_dict, checkIfExists: true )
    // Create channels 
    ch_fasta = channel.value( fasta )
        .map{ genome_fasta -> [ [ id:'fasta' ], genome_fasta ] }
    ch_fai = channel.value( fai )
        .map{ genome_fai -> [ [ id:'fai' ], genome_fai ] }
    ch_dict = channel.value( dict )
        .map{ genome_dict -> [ [ id:'dict'], genome_dict ] }


    // Quality control before the real pipeline starts  
    if ( params.run.PreQC ){
        PreQC( ch_input_bams, ch_fasta, ch_fai )
    }
    

    // Variant calling 
    if ( params.run.ShortVariants ){
        ShortVariants( ch_input_vcf, ch_input_bams )
    }


    // Filter variants 

    // CNV calling 
    if ( params.run.CNV ){
        CNVs( ch_input_bams, ch_input_vcf, ch_fasta, ch_fai, ch_dict )
    }


    // SV calling 

    // PostQC 




    // Software versions, one table per run in log/: the container image of every tool (configs/containers.config; the
    // image tag is the version that ran) plus the tool versions that nf-core modules report on the 'versions' topic.
    ch_images = channel.fromList( params.containers.collect { tool, image -> "image\t${tool}\t${image}" } )
    ch_reported = channel.topic('versions').map { _process_name, tool, version -> "reported\t${tool}\t${version}" }
    ch_images.mix( ch_reported )
        .unique()
        .collectFile( name: "${params.run_id}.software_versions.tsv", storeDir: "${params.out_dir}/log", sort: true, newLine: true,
                      seed: "source\ttool\tversion" )

    /* Additional tasks
        - Move the publish part to a specific config  
        - get the versions going
    */
}
