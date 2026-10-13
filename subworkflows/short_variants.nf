#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Include modules 
include { SnpSift } from '../modules/local/ShortVariants/SnpSift/main'
include { bgzip as SnpSift_bgzip ; bgzip as smurf_bgzip; bgzip as intersectPTATO_bgzip; bgzip as ptatoFilter_bgzip } from '../modules/nf-core/htslib/1.15/bgzip.nf'
include { tabix as SnpSift_tabix ; tabix as smurf_tabix ; tabix as shapeit_tabix; tabix as intersectPTATO_tabix; tabix as ptatoFilter_tabix } from '../modules/nf-core/htslib/1.15/tabix.nf'
include { smurf } from '../modules/local/ShortVariants/SMuRF/main'
include { shapeit } from '../modules/local/ShortVariants/ShapeIt_4_2_2/main' 
include { createABtable } from '../modules/local/ShortVariants/ABtables/CreateABtables/main' 
include { mergeABtable } from '../modules/local/ShortVariants/ABtables/MergeABtables/main' 
include { walker } from '../modules/local/ShortVariants/Walker/2.2.0/main' 
include { bgzip as walker_bgzip_htslib; bgzip as excludeIndels_bgzip_htslib; bgzip as test_snv_rf_bgzip_htslib } from '../modules/nf-core/htslib/1.15/bgzip.nf' 
include { tabix as walker_tabix_htslib; tabix as excludeIndels_tabix_htslib; tabix as test_snv_rf_tabix_htslib } from '../modules/nf-core/htslib/1.15/tabix.nf' 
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
include { intersectPTATO } from '../modules/local/ShortVariants/bedtools/intersectPTATO/main'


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
        SnpSift_bgzip( SnpSift.out )
        SnpSift_tabix( SnpSift_bgzip.out )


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
        smurf_bgzip( smurf.out.smurf_filtered_single_vcf
            .transpose()
            .map{ donor_id, somatic_vcf ->
                    def sample_id = somatic_vcf.getName().toString().replaceAll(/.SMuRF.filtered.vcf$/, '')
                [ donor_id, sample_id, somatic_vcf ]
            })
        smurf_tabix( smurf_bgzip.out )
        

        // abtables 
        def chr_maps = channel.value( files("${params.shapeit.maps}/*gmap.gz") )
        def chr_ref = channel.value( files("${params.shapeit.reference}/*") )
        chroms_file = file(params.shapeit.chroms)
        chroms = chroms_file.readLines()
        input_germline_vcfs_chroms = SnpSift_tabix.out.combine( chroms )
        shapeit( input_germline_vcfs_chroms, chr_ref, chr_maps )
        shapeit_tabix( shapeit.out
            .map{ donor_id, sample_id, _chrom, phased_vcf ->
            [ donor_id, sample_id, phased_vcf ]
            } )
        phased_vcfs = shapeit_tabix.out
            .map{ donor_id, sample_id, vcf_gz, vcf_tbi ->
            def vcf_name = vcf_gz.getName()
            def m = vcf_name =~ /.+\.(.+?)\.phased.vcf.gz/
            def chrom = m[0][1]
            [ donor_id, sample_id, chrom, vcf_gz, vcf_tbi ]
            }
        AB_input = phased_vcfs
            .combine( SnpSift_tabix.out, by: 0 )
            .combine( smurf_tabix.out, by: 0 )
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
        input_walker = SnpSift_tabix.out
            .join( ch_grouped_bams2, by: [0] )
            .combine( smurf_tabix.out, by: [0] )
        walker(input_walker)
        walker_bgzip_htslib( walker.out
            .map{ donor_id, sample_id, walker_vcf, _walker_bed, _walker_txt ->
                [ donor_id, sample_id, walker_vcf ]
            }
        )
        walker_tabix_htslib( walker_bgzip_htslib.out )


        // context beds 
        getContext(smurf_tabix.out)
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
        SplitVcfs( smurf_tabix.out )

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
        excludeIndels_bgzip_htslib( excludeIndels.out )
        excludeIndels_tabix_htslib( excludeIndels_bgzip_htslib.out )

        // SNV 
        somatic_snv_vcfs = SplitVcfs.out
            .map{
                donor_id, sample_id, snv_vcf, snv_tbi, _indel_vcf, _indel_tbi ->
                [donor_id, sample_id, snv_vcf, snv_tbi]
            }
        createSnvRfTable( mergeABtable.out.combine( groupbyAll.out, by: [0,1] ) )
        input_test_snv_rf = somatic_snv_vcfs.combine( createSnvRfTable.out, by: [0,1] )
        def rf_rds = file( "${params.resource_dir}/resources/hg38/snvs/randomforest/randomforest_v1.0.0.rds", checkIfExists: true )
        test_snv_rf( input_test_snv_rf, rf_rds )
        test_snv_rf_bgzip_htslib( test_snv_rf.out )
        test_snv_rf_tabix_htslib( test_snv_rf_bgzip_htslib.out )

        input_ptato_cutoff = test_snv_rf_tabix_htslib.out
            .join( walker_tabix_htslib.out, by: [0,1] )
        ptatoCutoff( input_ptato_cutoff )
        input_ptato_filter = ptatoCutoff.out
            .map{ donor_id, sample_id, _ptato_table, ptaprob_cutoff ->
                [ donor_id, sample_id, ptaprob_cutoff ]
            }
            .join( test_snv_rf_tabix_htslib.out, by: [0,1] )
            .join( walker_tabix_htslib.out, by: [0,1] )
        ptatoFilter(input_ptato_filter)
        // filtered VCF compressed + indexed, as in PTATO v1 (filter_ptato_vcfs.nf)
        ptatoFilter_bgzip( ptatoFilter.out )
        ptatoFilter_tabix( ptatoFilter_bgzip.out )
        ptato_filtered_vcfs_tables = ptatoFilter_tabix.out
            .join( ptatoCutoff.out.map{ donor_id, sample_id, ptato_table, _ptaprob_cutoff -> [ donor_id, sample_id, ptato_table ] }, by: [0,1] )


        // Intersect ptato
        ptato_combined_vcfs = test_snv_rf_tabix_htslib.out.combine( ptato_filtered_vcfs_tables, by: [0,1])
        snvs_ptato_vcfs = ptato_combined_vcfs.map{ donor_id, sample_id, ptato_vcfs, ptato_tbi , _ptato_filtered_vcfs, _ptato_filtered_tbi, _ptato_table ->
          [ donor_id, sample_id, ptato_vcfs, ptato_tbi ]
        }
        // input VCF keyed like the PTATO channels: [ donor_id (= run_id), sample_id, vcf, tbi ]
        input_vcfs_keyed = input_vcfs
            .map{ meta, vcf, tbi -> [ meta.run_id, meta.id, vcf, tbi ] }
        // SNV and indel VCFs of the same cell side by side (sample id repeated for the indel id column),
        // then all cells of the donor grouped
        input_intersect_vcfs = input_vcfs_keyed
            .combine(
                snvs_ptato_vcfs
                .join( excludeIndels_tabix_htslib.out, by: [0,1] )
                .map{ donor_id, sample_id, snv_vcf, snv_tbi, indel_vcf, indel_tbi ->
                    [ donor_id, sample_id, snv_vcf, snv_tbi, sample_id, indel_vcf, indel_tbi ] }
                .groupTuple( by: [0] )
            , by: [0] )
        intersectPTATO( input_intersect_vcfs )
        intersectPTATO_bgzip( intersectPTATO.out )
        intersectPTATO_tabix( intersectPTATO_bgzip.out )
        //*/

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
