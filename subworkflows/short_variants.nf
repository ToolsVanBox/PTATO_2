#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Include modules 
include { SnpSift } from '../modules/local/ShortVariants/SnpSift/main'
include { GERMLINE_BIALLELIC_SNVS } from '../modules/local/ShortVariants/biallelic_snvs/main'
include { GERMLINE_HETS } from '../modules/local/ShortVariants/germline_hets/main'
include { PTATO_SUMMARY } from '../modules/local/ShortVariants/summary/main'
include { PTATO_CLONAL_RESCUE } from '../modules/local/ShortVariants/clonal_rescue/main'
include { PTATO_DONOR_VCF } from '../modules/local/ShortVariants/summary/donor_vcf'
include { sortedGroup } from './grouping'
include { PTATO_POSTQC } from '../modules/local/ShortVariants/PTATO/postqc/main'
// bgzip + tabix: most steps now compress and index their own VCFs (bin/bgzip_tabix.py / .R, 2026-12-11; on Google
// Batch every task waits ~2 min for its VM). Separate tasks remain where the step's image has no htslib.
include { TABIX_BGZIPTABIX as SnpSift_bgziptabix; TABIX_BGZIPTABIX as intersectPTATO_bgziptabix } from '../modules/nf-core/tabix/bgziptabix/main'
include { TABIX_TABIX as shapeit_tabix } from '../modules/nf-core/tabix/tabix/main'     // SHAPEIT4 only
include { smurf } from '../modules/local/ShortVariants/SMuRF/main'
include { BCFTOOLS_ANNOTATE_GNOMAD } from '../modules/local/gnomad/annotate/main'
include { ANNOTATE_EXCLUDE_LISTS } from '../modules/local/exclude_lists/annotate/main'
include { ANNOTATE_BATCH_VCF } from '../modules/local/annotate_batch/main'
include { shapeit } from '../modules/local/ShortVariants/ShapeIt_4_2_2/main' 
include { shapeit5; SHAPEIT5_VCF } from '../modules/local/ShortVariants/ShapeIt_5_1_1/main' 
include { createABtable } from '../modules/local/ShortVariants/ABtables/CreateABtables/main' 
include { dioscuri } from '../modules/local/ShortVariants/Dioscuri/1.1.2/main'
include { PTATO_CNV_CELL; PTATO_CNV_BATCH } from '../modules/local/CNV/ptato_cnv/main'
include { DIOSCURI_BATCH_REPORT } from '../modules/local/ShortVariants/Dioscuri/1.1.2/batch_report'
include { getContext } from '../modules/local/ShortVariants/getContext/main' 
include { contextFeatures } from '../modules/local/ShortVariants/bedtools/features/main'
include { SplitVcfs } from '../modules/local/ShortVariants/GATK/4.2.6.1/splitVCF/main'
include { excludeIndels } from '../modules/local/ShortVariants/excludeIndels/main'
include { createSnvRfTable } from '../modules/local/ShortVariants/createRFtable/SNV/main'
include { test_snv_rf } from '../modules/local/ShortVariants/test_rf/main'
include { ptatoCutoff } from '../modules/local/ShortVariants/PTATO/cutoff/main'
include { ptatoFilter } from '../modules/local/ShortVariants/PTATO/filter/main'
include { ptatoIndelFilter } from '../modules/local/ShortVariants/PTATO/indelfilter/main'
include { intersectPTATO } from '../modules/local/ShortVariants/bedtools/intersectPTATO/main'


workflow ShortVariants {
    take: 
        input_vcfs
        bams
        fasta       // reference FASTA + index (Dioscuri QC: 96-channel profiles)
        fai
        ch_cobalt        // [ donor_id, cell, COBALT ratio file ]; empty without params.run.CNV
    main:
        // Retrieve the normal id 
        ch_normal_id = bams
            .filter { meta, _bam, _bai -> meta.sample_type == 'normal' }
            .map { meta, _bam, _bai -> meta.id }
            .collect() 

        // gnomAD common-allele marker (INFO/GNOMAD_COMMON, ASAP's module and resource), first, on the batch VCF: both
        // branches use it. Germline: known population SNPs (het in the normal + GNOMAD_COMMON) replace dbSNP rsIDs, which
        // ASAP does not write. Somatic: SMuRF keeps the marker on the candidates (no longer removed, 2026-11-20); PTATO
        // leaves them out of the calibration and the PASS calls and counts them ([PTATO] known_variant_info).
        def single_pass = params.annotate_single_pass.toString().toBoolean()   // gnomAD + exclude lists in ONE step (ANNOTATE_BATCH_VCF)
        // germline het VCF: 'bcftools' (bin/germline_hets.sh; written by ANNOTATE_BATCH_VCF when that step runs, else by
        // GERMLINE_HETS) or 'snpsift' (GERMLINE_BIALLELIC_SNVS -> SnpSift -> bgzip/tabix, as before 2026-12-12; same records)
        if ( !( params.germline_filter in [ 'bcftools', 'snpsift' ] ) ) {
            error "germline_filter must be bcftools or snpsift (got '${params.germline_filter}')"
        }
        def germline_bcftools = params.germline_filter == 'bcftools'
        def gnomad = null
        def gnomad_tbi = null
        if ( params.gnomad_annotation.toString().toBoolean() ) {
            gnomad = file( params.gnomad_common, checkIfExists: true )
            gnomad_tbi = file( "${params.gnomad_common}.tbi", checkIfExists: true )
            if ( !single_pass ) {
                BCFTOOLS_ANNOTATE_GNOMAD( input_vcfs, channel.value( [ gnomad, gnomad_tbi ] ) )
                ch_annotated_vcfs = BCFTOOLS_ANNOTATE_GNOMAD.out.vcf.join( BCFTOOLS_ANNOTATE_GNOMAD.out.tbi )
            } else {
                ch_annotated_vcfs = input_vcfs
            }
        } else {
            log.warn "gnomad_annotation = false: germline hets are selected by the all-samples rule only (no known SNPs), and known population variants are not marked"
            ch_annotated_vcfs = input_vcfs
        }

        // Exclude-list flags (2026-11-27), next on the batch VCF: the VCF's alleles left-aligned and split, then matched
        // against the indel exclude lists (position) and GATK's panel of normals (SNV allele / indel position); record-level
        // INFO flags that SMuRF passes on. Indel lists: PTAprob 1 in excludeIndels; panel: not PASS ([PTATO] fail_info_flags).
        def list_params = []
        if ( params.indel_exclude_lists.toString().toBoolean() ) {
            list_params << [ 'MIDDELKAMP_RECURRENT_INDEL', 'indel_positions', params.indels.excludeindellist ]
            list_params << [ 'CRITICAL_MASS_RECURRENT_INDEL', 'indel_positions', params.indels.criticalmass_indellist ]
        } else {
            log.warn "indel_exclude_lists = false: the Middelkamp and CriticalMass lists are not used (no indel is excluded by them)"
        }
        if ( params.gatk_pon_annotation.toString().toBoolean() ) {
            list_params << [ 'GATK_1000G_PON', 'pon', params.gatk_pon ]
        } else {
            log.warn "gatk_pon_annotation = false: calls in GATK's panel of normals are not flagged (GATK_1000G_PON)"
        }
        list_params.findAll { l -> !l[2] }.each { l -> log.warn "${l[0]}: no list given - this flag is not set" }
        def exclude_lists = list_params.findAll { l -> l[2] }.collect { l ->
            [ l[0], l[1], file( l[2], checkIfExists: true ), file( "${l[2]}.tbi", checkIfExists: true ) ] }
        def indel_list_flags = exclude_lists.findAll { l -> l[1] == 'indel_positions' }.collect { l -> l[0] }
        if ( exclude_lists ) {
            def names = exclude_lists.collect { l -> l[2].name }
            if ( names.unique( false ).size() != names.size() ) {
                error "Exclude lists must have different file names: ${names}"
            }
        }
        def annotate_batch = single_pass && ( gnomad || exclude_lists )
        ch_germline_hets = channel.empty()      // [ meta, germline.vcf.gz, tbi ] from ANNOTATE_BATCH_VCF
        if ( annotate_batch ) {
            // gnomAD marker and exclude-list flags in one pass over the genotypes (bin/annotate_batch_vcf.sh); with
            // germline_filter = 'bcftools' the germline het VCF in the same task
            ANNOTATE_BATCH_VCF( ch_annotated_vcfs, fasta, fai,
                                gnomad ? gnomad : [], gnomad_tbi ? gnomad_tbi : [],
                                exclude_lists.collectMany { l -> [ l[2], l[3] ] },
                                exclude_lists.collect { l -> "${l[0]}:${l[1]}:${l[2].name}".toString() },
                                germline_bcftools ? ch_normal_id : channel.value( [] ) )
            ch_annotated_vcfs = ANNOTATE_BATCH_VCF.out.vcf.join( ANNOTATE_BATCH_VCF.out.tbi )
            ch_germline_hets = ANNOTATE_BATCH_VCF.out.germline
        } else if ( exclude_lists ) {
            ANNOTATE_EXCLUDE_LISTS( ch_annotated_vcfs, fasta, fai,
                                    exclude_lists.collectMany { l -> [ l[2], l[3] ] },
                                    exclude_lists.collect { l -> "${l[0]}:${l[1]}:${l[2].name}".toString() } )
            ch_annotated_vcfs = ANNOTATE_EXCLUDE_LISTS.out.vcf.join( ANNOTATE_EXCLUDE_LISTS.out.tbi )
        }

        // Germline het VCF with all annotation fields for downstream steps: [ donor_id, sample_id, vcf.gz, tbi ]
        // (only biallelic SNVs with params.germline_biallelic_snvs; phase B3)
        if ( germline_bcftools ) {
            if ( !annotate_batch ) {
                GERMLINE_HETS( ch_annotated_vcfs, ch_normal_id )
                ch_germline_hets = GERMLINE_HETS.out.vcf
            }
            ch_germline_vcf = ch_germline_hets
                .map { meta, vcf, tbi -> [ meta.run_id ?: meta.id, meta.id, vcf, tbi ] }
        } else {
            if ( params.germline_biallelic_snvs.toString().toBoolean() ) {
                GERMLINE_BIALLELIC_SNVS( ch_annotated_vcfs )
                ch_germline_source = GERMLINE_BIALLELIC_SNVS.out.vcf
            } else {
                ch_germline_source = ch_annotated_vcfs
            }
            ch_snpsift_input = ch_germline_source
                .combine(ch_normal_id)
                .map { meta, vcf, tbi, normal_ids ->
                    tuple(
                        meta.run_id ?: meta.id,                   // val(donor_id)
                        meta.id,                                  // val(sample_id)
                        vcf,                                      // path(vcf_gz)
                        tbi,                                      // path(tbi)
                        normal_ids                                // val(normal_sample_ids)
                    )
                }
            SnpSift(ch_snpsift_input)
            SnpSift_bgziptabix( toNfcore( SnpSift.out ) )
            ch_germline_vcf = fromNfcore( SnpSift_bgziptabix.out.gz_tbi )
        }


        ch_smurf_vcfs = ch_annotated_vcfs

        // SMuRF + bgzip + tabix 
        def thresholds = file( params.thresholds_ini, checkIfExists: true )
        def blacklist = file( params.smurf.blacklist, checkIfExists: true )
        ch_grouped_bams = bams
            .map { meta, bam, bai ->
                tuple(meta.run_id, meta.id, bam, bai, meta )
            }
            .groupTuple(by: 0)
            .map { row -> sortedGroup(row, 1, 0) }          // by sample id: a stable SMuRF command line for -resume
        ch_smurf_input = ch_smurf_vcfs
            .map { meta, vcf, tbi->
                tuple(meta.run_id, meta.id, vcf, tbi)
                }
            .join(ch_grouped_bams, by: 0) // Joins on donor_id / run_id
            .map { donor_id, germline_sample_id, germline_vcf, germline_tbi, bam_sample_ids, bam_files, bai_files, metas ->
                
                // Strictly match on sample_type == 'normal'
                def normal_meta = metas.find { m -> m.sample_type == 'normal' }
                // Crash with an explicit Nextflow error if no normal sample is declared in metadata
                if (!normal_meta) {
                    error "ERROR [SMuRF Channel]: No sample with sample_type == 'normal' found for donor '${donor_id}'. " +
                        "Available samples: ${metas.collect { m -> "${m.id} (sample_type: ${m.sample_type})" }}"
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
        smurf(ch_smurf_input, thresholds, blacklist)
        // per-cell VCFs <germline_sample_id>_<cell>.SMuRF.filtered.vcf -> [ donor_id, '<germline_sample_id>_<cell>', vcf ],
        // the cell checked against the samplesheet's cells (phase B3: was a regex on the file name). SMuRF writes a
        // file for every non-control sample of the VCF; one without a BAM in the samplesheet is skipped with a warning.
        ch_smurf_cells = ch_smurf_input
            .map{ donor_id, germline_sample_id, _vcf, _tbi, bam_sample_ids, _bams, _bais, bulk_name ->
                def ids = bam_sample_ids instanceof List ? bam_sample_ids : [ bam_sample_ids ]
                [ donor_id, germline_sample_id, ids.findAll{ s -> s != bulk_name } ]
            }
        // [ donor_id, sample_id, vcf.gz, tbi ]: SMuRF bgzips and indexes the per-cell VCFs itself
        ch_somatic_vcf = smurf.out.smurf_filtered_single_vcf
            .join( ch_smurf_cells, by: 0 )
            .flatMap{ donor_id, vcfs, tbis, germline_sample_id, cells ->
                def suffix = '.SMuRF.filtered.vcf.gz'
                def prefix = "${germline_sample_id}_".toString()
                def tbi_of = [ tbis ].flatten().collectEntries { t -> [ (t.getName().toString()): t ] }
                [ vcfs ].flatten().collect{ f ->
                    def name = f.getName().toString()
                    def cell = ( name.startsWith(prefix) && name.endsWith(suffix) ) ?
                        name.substring(prefix.size(), name.size() - suffix.size()) : null
                    if ( !(cell in cells) ) {
                        log.warn "SMuRF wrote ${name}, which is not a cell of the samplesheet - skipped"
                        return null
                    }
                    [ donor_id, "${germline_sample_id}_${cell}".toString(), f, tbi_of["${name}.tbi".toString()] ]
                }.findAll{ x -> x != null }
            }
        

        // abtables 
        def chr_maps_files = files("${params.shapeit.maps}/*gmap.gz")
        def chr_ref_files = files("${params.shapeit.reference}/*")
        if ( !chr_maps_files || !chr_ref_files ) {
            error "SHAPEIT resources not found: ${params.shapeit.maps}/*gmap.gz (${chr_maps_files.size()} files), ${params.shapeit.reference}/* (${chr_ref_files.size()} files)"
        }
        chroms_file = file(params.shapeit.chroms, checkIfExists: true)
        chroms = chroms_file.readLines().collect { c -> c.trim() }.findAll { c -> c }
        input_germline_vcfs_chroms = ch_germline_vcf.combine( chroms )
        if ( params.shapeit_tool == 'shapeit5' ) {
            // SHAPEIT5 phase_common, single-threaded with a fixed seed (reproducible); per chromosome only its own map
            // and reference panel (+ index), found by name whether the files use "1" or "chr1"
            if ( (params.shapeit_threads as int) != 1 ) {
                log.warn "SHAPEIT5 with shapeit_threads = ${params.shapeit_threads}: results are not reproducible (one shared random-number generator); use 1"
            }
            def per_chrom = chroms.collectEntries { c ->
                def maps = filesForChrom(chr_maps_files, c)
                def refs = filesForChrom(chr_ref_files, c).findAll { f -> f.name.endsWith('.vcf.gz') || f.name.endsWith('.bcf') }
                def idx = filesForChrom(chr_ref_files, c).findAll { f -> f.name.endsWith('.tbi') || f.name.endsWith('.csi') }
                if ( maps.size() != 1 || refs.size() != 1 || idx.size() != 1 ) {
                    error "SHAPEIT resources for chromosome ${c}: expected 1 map, 1 reference panel and 1 index, found ${maps*.name}, ${refs*.name}, ${idx*.name}"
                }
                [ (c): [ refs[0], idx[0], maps[0] ] ]
            }
            shapeit5( input_germline_vcfs_chroms
                .map { donor_id, sample_id, vcf, tbi, chrom -> [ donor_id, sample_id, vcf, tbi, chrom ] + per_chrom[chrom] } )
            // [ donor_id, sample_id, chrom, vcf.gz, tbi ]: SHAPEIT5_VCF indexes its VCF itself
            SHAPEIT5_VCF( shapeit5.out.phased_bcf )
            phased_vcfs = SHAPEIT5_VCF.out.phased_vcf
        } else {
            // SHAPEIT4 4.2.2 (as in PTATO 2.0.0 before 2026-11-20; kept for comparison): all resource files staged
            shapeit( input_germline_vcfs_chroms, channel.value( chr_ref_files ), channel.value( chr_maps_files ) )
            // phased VCFs are already compressed: index only (the file itself travels in meta.vcf)
            // the chromosome travels in meta (phase B3: was parsed back from the file name)
            shapeit_tabix( shapeit.out.phased_vcf
                .map{ donor_id, sample_id, chrom, phased_vcf ->
                [ [ id: phased_vcf.name, donor_id: donor_id, sample_id: sample_id, chrom: chrom, vcf: phased_vcf ], phased_vcf ]
                } )
            phased_vcfs = shapeit_tabix.out.tbi
                .map{ meta, vcf_tbi -> [ meta.donor_id, meta.sample_id, meta.chrom, meta.vcf, vcf_tbi ] }
        }
        // allelic-balance table per cell: one task with all chromosomes of the donor (was a task per chromosome + a merge)
        ch_ab_phased = phased_vcfs
            .map { donor_id, _sample_id, chrom, vcf, tbi -> [ donor_id, chrom, vcf, tbi ] }
            .groupTuple( by: 0, size: chroms.size() )
            .map { row -> sortedGroup(row, 1, 1) }          // by file name: a stable command line for -resume
        AB_input = ch_ab_phased
            .combine( ch_germline_vcf, by: 0 )
            .combine( ch_somatic_vcf, by: 0 )
            .map{
            donor_id, ab_chroms, phased_vcf_gzs, phased_tbis, _germline_sample_id, germline_vcf_gz, germline_tbi, somatic_sample_id, somatic_vcf_gz, somatic_tbi ->
            [ donor_id, somatic_sample_id, ab_chroms, phased_vcf_gzs, phased_tbis, germline_vcf_gz, germline_tbi, somatic_vcf_gz, somatic_tbi ]
            }
        createABtable(AB_input, ch_normal_id)
        
        
        // Dioscuri 1.1.2 (replaces Walker 3.0.0, 2026-12-02) - per cell with only that cell's BAM. With
        // params.dioscuri_phased_qc (default) every cell also gets SHAPEIT's per-chromosome phased VCFs of its donor:
        // they join read-backed haplotype blocks and feed the phase QC page; Dioscuri then starts after all SHAPEIT
        // jobs of the donor.
        if ( params.dioscuri_phased_qc.toString().toBoolean() ) {
            ch_dioscuri_phased = phased_vcfs
                .map { donor_id, _sample_id, _chrom, vcf, tbi -> [ donor_id, vcf, tbi ] }
                .groupTuple( by: 0, size: chroms.size() )
                // sorted by name: a stable command line, so -resume finds the task again
                .map { donor_id, vcfs, tbis -> [ donor_id, vcfs.toSorted { f -> f.name }, tbis.toSorted { f -> f.name } ] }
        } else {
            ch_dioscuri_phased = ch_germline_vcf
                .map { donor_id, _germline_sample_id, _vcf, _tbi -> [ donor_id, [], [] ] }
        }
        ch_cell_bams = bams
            .map { meta, bam, bai -> [ meta.run_id, meta.id, bam, bai ] }
        input_dioscuri = ch_germline_vcf
            .combine( ch_somatic_vcf, by: 0 )
            .map { donor_id, germline_sample_id, germline_vcf, germline_tbi, sample_id, somatic_vcf, somatic_tbi ->
                def prefix = "${germline_sample_id}_".toString()
                def cell = sample_id.startsWith(prefix) ? sample_id.substring(prefix.size()) : sample_id
                [ donor_id, cell, germline_sample_id, germline_vcf, germline_tbi, sample_id, somatic_vcf, somatic_tbi ]
            }
            .combine( ch_cell_bams, by: [0,1] )
            .map { donor_id, cell, germline_sample_id, germline_vcf, germline_tbi, sample_id, somatic_vcf, somatic_tbi, bam, bai ->
                [ donor_id, germline_sample_id, germline_vcf, germline_tbi, [ cell ], [ bam ], [ bai ], sample_id, somatic_vcf, somatic_tbi ]
            }
            .combine( ch_dioscuri_phased, by: 0 )
        // reference signatures for the Dioscuri QC report (optional resource)
        def sig_file = params.dioscuri_signatures ? file(params.dioscuri_signatures) : null
        // refit set (params.signature_set): checked here, at the start, not when the first Dioscuri task runs
        def signature_names = params.signature_names.call(params.thresholds_ini, params.signature_set)
        params.signature_floor.call(params.thresholds_ini, params.signature_set)   // stops on a malformed <set>_floor
        if ( sig_file && sig_file.exists() ) {
            def columns = sig_file.readLines()[0].tokenize('\t')
            def missing = signature_names.findAll { n -> !( n in columns ) }
            if ( missing ) { error "signature_set: ${missing.join(', ')} not in ${sig_file} (columns: ${columns.drop(1).join(', ')})" }
        }
        if ( sig_file && !sig_file.exists() ) {
            log.warn "Dioscuri QC: signatures file ${params.dioscuri_signatures} not found - the signature pages are skipped"
            sig_file = null
        }
        // copy-number / LOH regions per cell (optional; columns sample, chrom, start, end[, copy_number, loh]): left out
        // of Dioscuri's artefact-model fit and flagged (DSR); PTAprob decides the calls there.
        def cnv_file = params.dioscuri_cnv_table ? file(params.dioscuri_cnv_table, checkIfExists: true) : null
        // params.run.CNV: copy-number / LOH calls per cell (depth + germline-het BAF, phased by SHAPEIT), then per batch.
        // Dioscuri waits for the batch table. A table given by hand (dioscuri_cnv_table) is used instead of it.
        ch_cnv_table = channel.value( cnv_file ?: [] )
        ch_cnv_files = channel.empty()      // [ donor_id, file ] of the CNV stage, for the PostQC report
        if ( params.run.CNV.toString().toBoolean() ) {
            if ( !( params.cnv_sex in [ 'auto', 'female', 'male', 'none' ] ) ) {
                error "cnv_sex must be auto, female, male or none (got '${params.cnv_sex}')"
            }
            def cnv_pon = file( params.cobalt.pon, checkIfExists: true )
            def cnv_centromeres = file( params.cnv.centromeres, checkIfExists: true )
            def cnv_genes = file( params.cnv.genes, checkIfExists: true )
            // one phased VCF per chromosome of the donor
            ch_cnv_phased = phased_vcfs
                .map { donor_id, _sample_id, _chrom, vcf, _tbi -> [ donor_id, vcf ] }
                .groupTuple( by: 0, size: chroms.size() )
                .map { donor_id, vcfs -> [ donor_id, vcfs.toSorted { f -> f.name } ] }
            ch_cnv_cells = ch_cobalt
                .combine( ch_germline_vcf.map { donor_id, _sample_id, vcf, tbi -> [ donor_id, vcf, tbi ] }, by: 0 )
                .combine( ch_cnv_phased, by: 0 )
            PTATO_CNV_CELL( ch_cnv_cells, ch_normal_id, cnv_pon, cnv_centromeres )
            PTATO_CNV_BATCH( PTATO_CNV_CELL.out.cnv
                    .map { donor_id, _cell, files -> [ donor_id, files ] }
                    .groupTuple( by: 0 )
                    .map { donor_id, files -> [ donor_id, files.flatten().toSorted { f -> f.name } ] },
                cnv_genes, optionalFile( params.cnv.cancer_genes, 'cancer gene list' ),
                optionalFile( params.cnv.amp_genes, 'amplified-gene table' ), cnv_centromeres )
            ch_cnv_files = PTATO_CNV_CELL.out.cnv
                .flatMap { donor_id, _cell, files -> [ files ].flatten().findAll { f -> f.name.endsWith('.cnv.bins.tsv') }.collect { f -> [ donor_id, f ] } }
            if ( !cnv_file ) {
                ch_cnv_table = PTATO_CNV_BATCH.out.regions.map { _donor_id, table -> table }.first()
            }
        }
        dioscuri( input_dioscuri, fasta, fai, ch_normal_id, sig_file ?: [], ch_cnv_table )
        ch_dioscuri_vcf = dioscuri.out.dioscuri_out       // Dioscuri's VCF, bgzipped + indexed in the same task
            .map{ donor_id, sample_id, dioscuri_vcf, dioscuri_tbi, _dioscuri_bed, _dioscuri_txt ->
                [ donor_id, sample_id, dioscuri_vcf, dioscuri_tbi ]
            }
        // one summary report for all cells of the run (the per-cell QC reports stay)
        DIOSCURI_BATCH_REPORT( dioscuri.out.qc
            .map { donor_id, _sample_id, _pdf, tsv -> [ donor_id, tsv ] }
            .groupTuple( by: 0 )
            .map { donor_id, tsvs -> [ donor_id, tsvs.toSorted { f -> f.name } ] } )


        // context BED per cell, then its genomic features (sort, closest / intersect per feature, groupby: one task)
        getContext(ch_somatic_vcf)
        // feature BED files checked at start-up; every file staged once (genebody.sorted.bed serves GENEBODY and TSB)
        def all_features = params.features.closest + params.features.intersect
        def feature_names = all_features.collect { f -> f[0] }
        if ( feature_names.unique( false ).size() != feature_names.size() ) {
            error "Feature names must be unique across features.closest and features.intersect: ${feature_names}"
        }
        def feature_files = all_features.collect { f -> file( f[1], checkIfExists: true ) }.unique { f -> f.toString() }
        if ( feature_files.collect { f -> f.name }.unique( false ).size() != feature_files.size() ) {
            error "Feature BED files must have different file names: ${feature_files*.toString()}"
        }
        def as_spec = { fs -> fs.collect { f -> [ f[0], file( f[1] ).name, f[2] ] } }
        contextFeatures( getContext.out, feature_files, as_spec.call( params.features.closest ), as_spec.call( params.features.intersect ) )
        ch_context_bed = contextFeatures.out.sorted_bed

        // split VCFs 
        SplitVcfs( ch_somatic_vcf )

        // indels 
        // the indel exclude lists were matched on the batch VCF (ANNOTATE_EXCLUDE_LISTS): excludeIndels sets PTAprob 1 for
        // their INFO flags (and for C/T insertions in homopolymers of 5+, flag PTA_HOMOPOLYMER_INSERTION)
        somatic_indel_vcfs = SplitVcfs.out
            .map{
                donor_id, sample_id, _snv_vcf, _snv_tbi, indel_vcf, indel_tbi ->
                [donor_id, sample_id, indel_vcf, indel_tbi]
            }
        indel_input_files = somatic_indel_vcfs
            .combine( ch_context_bed, by: [0,1] )
            .map{ donor_id, sample_id, vcf, tbi, context -> [ donor_id, sample_id, vcf, tbi, context, indel_list_flags ? indel_list_flags.join(',') : '-' ] }
        excludeIndels( indel_input_files )
        ch_indel_ptato_vcf = excludeIndels.out              // [ donor_id, sample_id, vcf.gz, tbi ]
        // filtered indels (as PTATO v1): <cell>.indels.ptato.filtered.vcf.gz, read by ASAP's interval-list script;
        // and every candidate with the PTATO / Dioscuri annotation: published as <cell>.indels.ptato.vcf.gz
        ptatoIndelFilter( ch_indel_ptato_vcf.join( ch_dioscuri_vcf, by: [0,1] ) )

        // SNV 
        somatic_snv_vcfs = SplitVcfs.out
            .map{
                donor_id, sample_id, snv_vcf, snv_tbi, _indel_vcf, _indel_tbi ->
                [donor_id, sample_id, snv_vcf, snv_tbi]
            }
        createSnvRfTable( createABtable.out.combine( contextFeatures.out.features, by: [0,1] ) )
        input_test_snv_rf = somatic_snv_vcfs.combine( createSnvRfTable.out, by: [0,1] )
        def rf_rds = file( params.snvs.randomforest, checkIfExists: true )
        test_snv_rf( input_test_snv_rf, rf_rds )
        ch_snv_ptato_vcf = test_snv_rf.out                 // [ donor_id, sample_id, vcf.gz, tbi ]

        input_ptato_cutoff = ch_snv_ptato_vcf
            .join( ch_dioscuri_vcf, by: [0,1] )
        ptatoCutoff( input_ptato_cutoff )
        input_ptato_filter = ptatoCutoff.out.ptatofilter_out
            .map{ donor_id, sample_id, _ptato_table, ptaprob_cutoff ->
                [ donor_id, sample_id, ptaprob_cutoff ]
            }
            .join( ch_snv_ptato_vcf, by: [0,1] )
            .join( ch_dioscuri_vcf, by: [0,1] )
        ptatoFilter(input_ptato_filter)
        // filtered VCF compressed + indexed (in ptatoFilter), as in PTATO v1 (filter_ptato_vcfs.nf)
        ch_snv_filtered = ptatoFilter.out.ptatofilter_out  // [ donor_id, sample_id, vcf.gz, tbi ]
        // every candidate with the PTATO / Dioscuri annotation: published as <cell>.snvs.ptato.vcf.gz
        // Clonal rescue (params.clonal_rescue; thresholds.ini [PTATO] clonal_rescue_*): the published complete VCFs also mark SNVs that are PASS in
        // other cells of the batch. The QC report reads them too (it counts the rescued records).
        ch_snv_complete = ptatoFilter.out.annotated_gz     // [ donor_id, sample_id, vcf.gz, tbi ]
        if ( params.clonal_rescue.toString().toBoolean() ) {
            PTATO_CLONAL_RESCUE( ptatoFilter.out.annotated
                .map{ donor_id, _sample_id, vcf -> [ donor_id, vcf ] }
                .groupTuple( by: 0 )
                .map{ donor_id, vcfs -> [ donor_id, vcfs.toSorted { f -> f.name } ] }
                .join( smurf.out.smurf_vcf, by: 0 ) )
            // bgzipped + indexed by PTATO_CLONAL_RESCUE itself
            ch_snv_complete = PTATO_CLONAL_RESCUE.out.annotated
                .flatMap{ donor_id, vcfs, tbis ->
                    def tbi_of = [ tbis ].flatten().collectEntries { t -> [ (t.name.toString()): t ] }
                    [ vcfs ].flatten().collect{ f ->
                        [ donor_id, f.name.replace('.snvs.ptato.annotated.vcf.gz', ''), f, tbi_of["${f.name}.tbi".toString()] ] } }
        }
        ptato_filtered_vcfs_tables = ch_snv_filtered
            .join( ptatoCutoff.out.ptatofilter_out.map{ donor_id, sample_id, ptato_table, _ptaprob_cutoff -> [ donor_id, sample_id, ptato_table ] }, by: [0,1] )


        // Intersect ptato
        ptato_combined_vcfs = ch_snv_ptato_vcf.combine( ptato_filtered_vcfs_tables, by: [0,1])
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
                .join( ch_indel_ptato_vcf, by: [0,1] )
                .map{ donor_id, sample_id, snv_vcf, snv_tbi, indel_vcf, indel_tbi ->
                    [ donor_id, sample_id, snv_vcf, snv_tbi, sample_id, indel_vcf, indel_tbi ] }
                .groupTuple( by: [0] )
                .map { row -> sortedGroup(row, 1, 0) }
            , by: [0] )
        intersectPTATO( input_intersect_vcfs )
        intersectPTATO_bgziptabix( toNfcore( intersectPTATO.out ) )

        // summary table per batch (phase B3): per cell SMuRF calls, cutoff, PASS SNVs / indels, Dioscuri decisions
        ch_summary_input = ch_somatic_vcf
            .map{ donor_id, sample_id, vcf, _tbi -> [ donor_id, sample_id, vcf ] }
            .join( ch_snv_filtered.map{ donor_id, sample_id, vcf, _tbi -> [ donor_id, sample_id, vcf ] }, by: [0,1] )
            .join( ptatoCutoff.out.ptatofilter_out.map{ donor_id, sample_id, _table, cutoff -> [ donor_id, sample_id, cutoff ] }, by: [0,1] )
            .join( ptatoIndelFilter.out.ptatofilter_out.map{ donor_id, sample_id, vcf, _tbi -> [ donor_id, sample_id, vcf ] }, by: [0,1] )
            .groupTuple( by: 0 )
            .map { row -> sortedGroup(row, 1, 0) }
        PTATO_SUMMARY( ch_summary_input )

        // annotated donor VCF per batch (phase B3): PTAprob used, PASS/FAIL, Dioscuri DS / DSP / DSC / DSR per cell
        def vcf_only = { ch -> ch.map{ donor_id, sample_id, vcf, _tbi -> [ donor_id, sample_id, vcf ] } }
        ch_donor_vcf_input = vcf_only.call( ch_snv_ptato_vcf )
            .join( vcf_only.call( ch_snv_filtered ), by: [0,1] )
            .join( vcf_only.call( ch_indel_ptato_vcf ), by: [0,1] )
            .join( vcf_only.call( ptatoIndelFilter.out.ptatofilter_out ), by: [0,1] )
            .join( vcf_only.call( ch_dioscuri_vcf ), by: [0,1] )
            .join( ptatoCutoff.out.ptatofilter_out.map{ donor_id, sample_id, _table, cutoff -> [ donor_id, sample_id, cutoff ] }, by: [0,1] )
            .groupTuple( by: 0 )
            .map { row -> sortedGroup(row, 1, 0) }
        PTATO_DONOR_VCF( ch_donor_vcf_input )               // bgzipped + indexed in the same task

        // PostQC report per batch (qc/post/): per cell the filtering, burden, spectra, germline recovery and QC
        if ( params.run.PostQC.toString().toBoolean() ) {
            def one = { donor_id, _sample_id, file -> [ donor_id, file ] }
            ch_postqc_files = ch_snv_complete.map{ d, s, vcf, _tbi -> [ d, s, vcf ] }.map( one )
                .mix( ptatoIndelFilter.out.annotated.map{ d, s, vcf, _tbi -> [ d, s, vcf ] }.map( one ),
                      ptatoCutoff.out.ptatofilter_out.flatMap{ d, _s, table, cutoff -> [ [ d, table ], [ d, cutoff ] ] },
                      ptatoCutoff.out.cosine.map( one ),
                      dioscuri.out.qc.map{ d, _s, _pdf, tsv -> [ d, tsv ] },
                      ch_cnv_files )
                .groupTuple( by: 0 )
                .map { donor_id, files -> [ donor_id, files.toSorted { f -> f.name } ] }
            // germline recovery reads the annotated input VCF (all records: SNVs and indels), not the germline path's
            // VCF (biallelic SNVs only with germline_biallelic_snvs, so the indel recovery was always 0 sites)
            PTATO_POSTQC( ch_postqc_files.combine( ch_annotated_vcfs.map{ meta, vcf, tbi -> [ meta.run_id ?: meta.id, vcf, tbi ] }, by: 0 ),
                          ch_normal_id, thresholds, sig_file ?: [], ch_cnv_table )
        }

        // + merge 

        // get germline vcf? 
        
        


        // ToDo: 
        // Should we build in a check if input vcf is zipped? 
        // Lower resources for snpsift? 
        // Will this workflow be to big?
        // Get bedtools to be nf-core 
            // How does this handle the additional files? 
            // Do the restarts work correctly for these steps? 
        // Metro flow? 
        // Remove the files and place them correctly in a config file 
}


// Files of one chromosome among the SHAPEIT resources: the chromosome name ("1" or "chr1" alike) delimited by
// non-alphanumeric characters, e.g. chr1.b38.gmap.gz or ..._chr1.filtered...vcf.gz (not chr10 / chr11 ...)
def filesForChrom(files, chrom) {
    def c = chrom.toString().replaceFirst(/^chr/, '')
    def pattern = java.util.regex.Pattern.compile('(^|[^A-Za-z0-9])(chr)?' + java.util.regex.Pattern.quote(c) + '([^A-Za-z0-9]|$)')
    return files.findAll { f -> pattern.matcher(f.name).find() }
}

// [ donor_id, sample_id, file ] -> nf-core [ meta, file ]. meta.id is the file name without its extension, so the
// compressed file keeps the old name (<name>.vcf -> <name>.vcf.gz) that later steps rely on.
def toNfcore(ch) {
    return ch.map{ donor_id, sample_id, f -> [ [ id: f.baseName, donor_id: donor_id, sample_id: sample_id ], f ] }
}

// nf-core [ meta, gz, tbi ] -> [ donor_id, sample_id, gz, tbi ] (the tuple layout the PTATO steps use)
def fromNfcore(ch) {
    return ch.map{ meta, gz, tbi -> [ meta.donor_id, meta.sample_id, gz, tbi ] }
}


// A resource file that only adds labels: [] (not staged) with a warning if it is not set or absent.
def optionalFile(path, what) {
    if ( !path ) { return [] }
    def f = file( path )
    if ( f.exists() ) { return f }
    log.warn "CNV: ${what} ${path} not found - focal amplifications are labelled without it"
    return []
}
