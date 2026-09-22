#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Include modules 
include { SnpSift } from '../modules/local/ShortVariants/SnpSift/main'
include { bgzip as bgzip1 ; bgzip as bgzip2 } from '../modules/nf-core/htslib/1.15/bgzip.nf'
include { tabix as tabix1 ; tabix as tabix2 ; tabix as tabix3 } from '../modules/nf-core/htslib/1.15/tabix.nf'
include { smurf } from '../modules/local/ShortVariants/SMuRF/main'
include { shapeit } from '../modules/local/ShortVariants/ShapeIt_4_2_2/main' 
include { createABtable } from '../modules/local/ShortVariants/ABtables/CreateABtables/main' 
include { mergeABtable } from '../modules/local/ShortVariants/ABtables/MergeABtables/main' 
include { walker } from '../modules/local/ShortVariants/Walker/2.2.0/main' 
include { bgzip as bgzip_htslib; bgzip as bgzip_htslib2; bgzip as bgzip_htslib3 } from '../modules/nf-core/htslib/1.15/bgzip.nf' 
include { tabix as tabix_htslib; tabix as tabix_htslib2; tabix as tabix_htslib3 } from '../modules/nf-core/htslib/1.15/tabix.nf' 
include { getContext } from '../modules/local/ShortVariants/getContext/main' 
include { sort } from '../modules/local/ShortVariants/bedtools/sort/main' 
include { closest } from '../modules/local/ShortVariants/bedtools/closest/main' 
include { groupby as groupby1; groupby as groupby2  } from '../modules/local/ShortVariants/bedtools/groupby/main' 
include { intersect } from '../modules/local/ShortVariants/bedtools/intersect/main'
include { intersectAll } from '../modules/local/ShortVariants/bedtools/intersectAll/main'
include { groupbyAll } from '../modules/local/ShortVariants/bedtools/groupbyAll/main'
include { SplitVcfs } from '../modules/local/ShortVariants/GATK/4.2.6.1/splitVCF/main'
include { excludeIndels } from '../modules/local/ShortVariants/excludeIndels/main'
include { createSnvRfTable } from '../modules/local/ShortVariants/createRFtable/SNV/main'
include { test_snv_rf } from '../modules/local/ShortVariants/test_rf/main'
include { ptatoCutoff } from '../modules/local/ShortVariants/PTATO/cutoff/main'
include { ptatoFilter } from '../modules/local/ShortVariants/PTATO/filter/main'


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
        bgzip1( SnpSift.out )
        tabix1( bgzip1.out )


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
        smurf(ch_smurf_input, config)
        bgzip2( smurf.out.smurf_filtered_single_vcf
            .transpose()
            .map{ donor_id, somatic_vcf ->
                    def sample_id = somatic_vcf.getName().toString().replaceAll(/.SMuRF.filtered.vcf$/, '')
                [ donor_id, sample_id, somatic_vcf ]
            })
        tabix2( bgzip2.out )
        

        // abtables 
        def chr_maps = channel.value( files("${params.shapeit.maps}/*gmap.gz") )
        def chr_ref = channel.value( files("${params.shapeit.reference}/*") )
        chroms_file = file(params.shapeit.chroms)
        chroms = chroms_file.readLines()
        input_germline_vcfs_chroms = tabix1.out.combine( chroms )
        shapeit( input_germline_vcfs_chroms, chr_ref, chr_maps )
        tabix3( shapeit.out
            .map{ donor_id, sample_id, _chrom, phased_vcf ->
            [ donor_id, sample_id, phased_vcf ]
            } )
        phased_vcfs = tabix3.out
            .map{ donor_id, sample_id, vcf_gz, vcf_tbi ->
            def vcf_name = vcf_gz.getName()
            //tbi_name = vcf_tbi.getName()
            //vcf_gz = vcf_gz.copyTo("${params.out_dir}/intermediate/short_variants/shapeit/${donor_id}/${vcf_name}")
            //vcf_tbi = vcf_tbi.copyTo("${params.out_dir}/intermediate/short_variants/shapeit/${donor_id}/${tbi_name}")
            def m = vcf_name =~ /.+\.(.+?)\.phased.vcf.gz/
            def chrom = m[0][1]
            [ donor_id, sample_id, chrom, vcf_gz, vcf_tbi ]
            }
        AB_input = phased_vcfs
            .combine( tabix1.out, by: 0 )
            .combine( tabix2.out, by: 0 )
            .map{
            donor_id, _phased_sample_id, chrom, phased_vcf_gz, phased_tbi, _germline_sample_id, germline_vcf_gz, germline_tbi, somatic_sample_id, somatic_vcf_gz, somatic_tbi ->
            [ donor_id, somatic_sample_id, chrom, phased_vcf_gz, phased_tbi, germline_vcf_gz, germline_tbi, somatic_vcf_gz, somatic_tbi ]
            }
        createABtable(AB_input)
        mergeABtable(createABtable.out.groupTuple( by: [0,1] ))
        
        
        // walker
        ch_grouped_bams2 = bams
            .map { meta, bam, bai ->
                tuple(meta.run_id, meta.id, bam, bai )
            }
            .groupTuple(by: 0)
        input_walker = tabix1.out
            .join( ch_grouped_bams2, by: [0] )
            .combine( tabix2.out, by: [0] )
        walker(input_walker)
        bgzip_htslib( walker.out
            .map{ donor_id, sample_id, walker_vcf, _walker_bed, _walker_txt ->
                [ donor_id, sample_id, walker_vcf ]
            }
        )
        tabix_htslib( bgzip_htslib.out )


        // context beds 
        getContext(tabix2.out)
        sort(getContext.out)


        // features 
        closest_features = channel.from( params.features.closest )
        closest_input_files = sort.out.combine( closest_features )
        closest( closest_input_files )
        groupby1( closest.out )


        // intersect 
        intersect_features = channel.from( params.features.intersect )
        intersect_input_files = sort.out.combine( intersect_features ) 
        intersect( intersect_input_files )
        groupby2( intersect.out )


        // groupby 
        merged_features = groupby2.out.groupTuple( by: [0,1] ).join( groupby1.out.groupTuple( by: [0,1] ), by: [0,1] )
        input_files = sort.out.join(merged_features, by: [0,1] )
        intersectAll( input_files )
        groupbyAll( intersectAll.out )

        // split VCFs 
        SplitVcfs( tabix2.out )

        // indels 
        excludeindellist = channel.value( files("${params.resource_dir}/resources/hg38/indels/excludeindellist/PTA_Indel_ExcludeIndellist_normNoGTrenamed.vcf.gz"))
        somatic_indel_vcfs = SplitVcfs.out
            .map{
                donor_id, sample_id, _snv_vcf, _snv_tbi, indel_vcf, indel_tbi ->
                [donor_id, sample_id, indel_vcf, indel_tbi]
            }
        indel_input_files = somatic_indel_vcfs
            .combine( sort.out, by: [0,1] )
            .combine( excludeindellist )
        excludeIndels( indel_input_files )
        bgzip_htslib2( excludeIndels.out )
        tabix_htslib2( bgzip_htslib2.out )

        // SNV 
        somatic_snv_vcfs = SplitVcfs.out
            .map{
                donor_id, sample_id, snv_vcf, snv_tbi, _indel_vcf, _indel_tbi ->
                [donor_id, sample_id, snv_vcf, snv_tbi]
            }
        mergeABtable.out.view()
        groupbyAll.out.view()
        createSnvRfTable( mergeABtable.out.combine( groupbyAll.out, by: [0,1] ) )
        createSnvRfTable.out.view()
        somatic_snv_vcfs.view()
        input_test_snv_rf = somatic_snv_vcfs.combine( createSnvRfTable.out, by: [0,1] )
        input_test_snv_rf.view()
        def rf_rds = file( "${params.resource_dir}/resources/hg38/snvs/randomforest/randomforest_v1.0.0.rds", checkIfExists: true )
        test_snv_rf( input_test_snv_rf, rf_rds )
        bgzip_htslib3( test_snv_rf.out )
        tabix_htslib3( bgzip_htslib3.out )

        input_ptato_cutoff = tabix_htslib3.out
            .join( tabix_htslib.out, by: [0,1] )
        ptatoCutoff( input_ptato_cutoff )
        input_ptato_filter = ptatoCutoff.out
            .map{ donor_id, sample_id, _ptato_table, ptaprob_cutoff ->
                [ donor_id, sample_id, ptaprob_cutoff ]
            }
            .join( tabix_htslib3.out, by: [0,1] )
            .join( tabix_htslib.out, by: [0,1] )
        ptatoFilter(input_ptato_filter)


        input_ptato_cutoff.view()
        input_ptato_filter.view()
        
        // + merge 

        // get germline vcf? 
        
        


        // ToDo: 
        // Should we build in a check if input vcf is zipped? 
        // Change bgzip and tabix with nf-core versions
        // Lower resources for snpsift? 
        // Will this workflow be to big?
        // Update shapit? 
            // Shapit 4 vs 5 
            // eagle2?
        // Get bedtools to be nf-core 
            // How does this handle the additional files? 
            // Do the restarts work correctly for these steps? 
        // Metro flow? 
        // Remove the files and place them correctly in a config file 
        // Check if for walker you need all bam files or just the file that you target
}
