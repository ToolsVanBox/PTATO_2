#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Include modules 
//include { smurf } from '../modules/local/ShortVariants/SMuRF/main'
include { SnpSift } from '../modules/local/ShortVariants/SnpSift/main'

workflow ShortVariants {
    take: 
        input_vcfs
        bams
    main:
        // Create germline vcf 
        input_vcfs.view()
        SnpSift(input_vcfs)

        // SMuRF + bgzip + tabix 
        
        bams.view()
        
        /*def config = file( params.smurf.config, checkIfExists: true )
        input_SMuRF = input_vcfs
            .join( bams, by: [0] )
            .join( channel.from( params.bulk_names ).groupTuple( by: [0] ) )
        input_SMuRF.view()
        */

        // abtables 
        // walker
        // context beds 
        // features 
        // intersect 
        // groupby 
        // indels + merge 
        // get germline vcf? 
        
        
        //input_vcfs.view()


        // ToDo: 
        // Should we build in a check if input vcf is zipped? 
        // Change bgzip and tabix with nf-core versions
}