// ResolveOME artefact pre-filter (params.run.ResolveomeFilter): removes artefact SNVs from the input VCF before
// PTATO. Port of BCN_Nadeu_CustomPTAFiltering (Nadeu lab). Thresholds: [ResolveOME] in thresholds.ini.

include { sortedGroup } from './grouping'
include { RESOLVEOME_POSITIONS; RESOLVEOME_PILEUP; RESOLVEOME_CONVERT; RESOLVEOME_FILTER; RESOLVEOME_APPLY } from '../modules/local/Resolveome/main'

workflow ResolveomeFilter {
    take:
        input_vcfs      // [ meta, vcf, tbi ]  (one batch VCF)
        bams            // [ meta, bam, bai ]  (cells and the normal)
        fasta           // path
        fai             // path
    main:
        def ini = params.read_thresholds.call(params.thresholds_ini).ResolveOME
        def thr = [ ini.median_vaf_min, ini.median_vaf_inclusive, ini.sd_bpstart_min, ini.min_alt_reads_strand ]
        def rna_editing = file( params.resolveome.rna_editing, checkIfExists: true )

        RESOLVEOME_POSITIONS( input_vcfs )
        ch_pileup_input = bams
            .map { meta, bam, bai -> [ meta.run_id, meta, bam, bai ] }
            .combine( RESOLVEOME_POSITIONS.out.positions.map { meta, positions -> [ meta.run_id, positions ] }, by: 0 )
            .map { _run_id, meta, bam, bai, positions -> [ meta, bam, bai, positions ] }
        RESOLVEOME_PILEUP( ch_pileup_input, channel.value( [ fasta, fai ] ), ini.base_quality, ini.mapping_quality )
        RESOLVEOME_CONVERT( RESOLVEOME_PILEUP.out.pileups )

        ch_tables = RESOLVEOME_CONVERT.out.tables
            .map { meta, bpstart, vaf -> [ meta.run_id, meta.id, bpstart, vaf ] }
            .groupTuple( by: 0 )
            .map { row -> sortedGroup(row, 1, 0) }
        RESOLVEOME_FILTER( ch_tables, rna_editing, thr )

        ch_apply_input = input_vcfs
            .map { meta, vcf, tbi -> [ meta.run_id, meta, vcf, tbi ] }
            .join( RESOLVEOME_FILTER.out.removed, by: 0 )
            .map { _run_id, meta, vcf, tbi, removed -> [ meta, vcf, tbi, removed ] }
        RESOLVEOME_APPLY( ch_apply_input )
    emit:
        vcf = RESOLVEOME_APPLY.out.vcf      // [ meta, filtered vcf, tbi ] - replaces the input VCF downstream
}
