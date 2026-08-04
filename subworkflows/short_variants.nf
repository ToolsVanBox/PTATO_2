#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Include modules 
//include { smurf } from '../modules/local/ShortVariants/SMuRF/main'
include { SnpSift } from '../modules/local/ShortVariants/SnpSift/main'
include { bgzip } from '../modules/nf-core/htslib/1.15/bgzip.nf'
include { tabix } from '../modules/nf-core/htslib/1.15/tabix.nf'


workflow ShortVariants {
    take: 
        input_vcfs
        bams
    main:
        // Retrieve the normal id 
        ch_normal_id = bams
            .filter { meta, _bam, _bai -> meta.sample_type == 'normal' }
            .map { meta, _bam, _bai -> meta.id }
            .collect() 

        // Create germline vcf
        ch_snpsift_input = input_vcfs
            .combine(ch_normal_id)
            .map { meta, vcf, tbi, normal_ids ->
                tuple(
                    meta.run_id ?: meta.run_id ?: meta.id,  // val(donor_id)
                    meta.id,                                  // val(sample_id)
                    vcf,                                      // path(vcf_gz)
                    tbi,                                      // path(tbi)
                    normal_ids                                // val(normal_sample_ids)
                )
            }
        SnpSift(ch_snpsift_input)
        bgzip( SnpSift.out )
        tabix( bgzip.out )


        // SMuRF + bgzip + tabix 
        
        //bams.view()
        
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
        // Lower resources for snpsift? 
        // Will this workflow be to big?
}