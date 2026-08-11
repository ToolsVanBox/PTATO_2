#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Include modules 
include { SnpSift } from '../modules/local/ShortVariants/SnpSift/main'
include { bgzip } from '../modules/nf-core/htslib/1.15/bgzip.nf'
include { tabix } from '../modules/nf-core/htslib/1.15/tabix.nf'
include { smurf } from '../modules/local/ShortVariants/SMuRF/main'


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

        // Create germline vcf with all annotation fields for downstream steps 
        ch_snpsift_input = input_vcfs
            .combine(ch_normal_id)
            .map { meta, vcf, tbi, normal_ids ->
                tuple(
                    meta.run_id ?: meta.run_id ?: meta.id,    // val(normal_id)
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
        def config = file( params.smurf.config, checkIfExists: true )
        ch_grouped_bams = bams
            .map { meta, bam, bai ->
                tuple(meta.run_id, meta.id, bam, bai, meta )
            }
            .groupTuple(by: 0)
        ch_smurf_input = input_vcfs // tabix.out
            .map { meta, vcf, tbi->
                tuple(meta.run_id, meta.id, vcf, tbi)
                }
            .join(ch_grouped_bams, by: 0) // Joins on donor_id / run_id
            .map { donor_id, germline_sample_id, germline_vcf, germline_tbi, bam_sample_ids, bam_files, bai_files, metas ->
                
                // Strictly match on sample_type == 'normal'
                def normal_meta = metas.find { it.sample_type == 'normal' }
                
                // Crash with an explicit Nextflow error if no normal sample is declared in metadata
                if (!normal_meta) {
                    error "ERROR [SMuRF Channel]: No sample with sample_type == 'normal' found for donor '${donor_id}'. " +
                        "Available samples: ${metas.collect { "${it.id} (sample_type: ${it.sample_type})" }}"
                }

                def bulk_name = normal_meta.id // Extract exact normal sample ID

                tuple(
                    donor_id,             // val(donor_id)
                    germline_sample_id,   // val(germline_sample_id)
                    germline_vcf,         // path(germline_vcf)
                    germline_tbi,         // path(germline_tbi)
                    bam_sample_ids,       // val(bam_sample_ids) - List of IDs
                    bam_files,            // path(bam_files)     - List of BAM paths
                    bai_files,            // path(bai_files)     - List of BAI paths
                    bulk_name             // val(bulk_name)      - String ID of normal sample
                )
            } 
        /*ch_grouped_bams = bams
            .map { meta, bam, bai ->
                tuple(meta.run_id, meta.id, bam, bai, meta)
            }
            .groupTuple(by: 0)
        ch_smurf_input = tabix.out
            .join(ch_grouped_bams, by: 0) // Joins on run_id
            .map { donor_id, germline_sample_id, germline_vcf, germline_tbi, bam_sample_ids, bam_files, bai_files, metas ->
                def normal_meta = metas.find { it.sample_type == 'normal' } ?: ''
                def bulk_name = normal_meta ? normal_meta.id : 'PMC21586MSCBULK'
                tuple(
                    donor_id,             // val(run_id)
                    germline_sample_id,   // val(germline_sample_id)
                    germline_vcf,         // path(germline_vcf)
                    germline_tbi,         // path(germline_tbi)
                    bam_sample_ids,       // val(bam_sample_ids) - List of IDs
                    bam_files,            // path(bam_files)     - List of BAM paths
                    bai_files,            // path(bai_files)     - List of BAI paths
                    bulk_name    // val(bulk_names)     - List of names/types
                )
            }
        */
        ch_grouped_bams.view()
        input_vcfs.view()
        ch_smurf_input.view { "SMURF INPUT: $it" }
        smurf(ch_smurf_input, config)
        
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
