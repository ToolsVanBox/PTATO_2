#!/usr/bin/env nextflow

nextflow.enable.dsl=2

// Include modules and subworkflows 
include { samplesheetToList } from 'plugin/nf-schema'
include { PreQC } from '../subworkflows/PreQC.nf'
include { ShortVariants } from '../subworkflows/short_variants.nf'
include { CNVs } from '../subworkflows/CNVs.nf'
include { ResolveomeFilter } from '../subworkflows/resolveome_filter.nf'


workflow PTATO {
    // Samplesheet -> rows [ meta, file, file_index ], checked before anything runs
    // nf-schema reads a sample name made of digits only (e.g. a batch VCF row '10') as a number: back to text, as written
    def samplesheet = samplesheetToList(params.input, "${projectDir}/assets/schema_input.json")
        .collect { row -> [ row[0] + [ id: row[0].id.toString() ] ] + row.drop(1) }
    checkSamplesheet(samplesheet)
    checkThresholds()
    checkResourceDir()
    ch_input = channel.fromList(samplesheet)
    // Split the input into branches, based upon the file_type
    ch_branched_inputs = ch_input.branch { row ->
        bam: row[0].file_type == "bam"
        vcf: row[0].file_type == "vcf"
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
    if ( params.run.PreQC.toString().toBoolean() ){
        PreQC( ch_input_bams, ch_fasta, ch_fai )
    }
    

    // ResolveOME kits: remove the kit's artefact SNVs from the VCF first (off by default)
    if ( params.run.ResolveomeFilter.toString().toBoolean() ){
        ResolveomeFilter( ch_input_vcf, ch_input_bams, fasta, fai )
        ch_calling_vcf = ResolveomeFilter.out.vcf
    } else {
        ch_calling_vcf = ch_input_vcf
    }

    // Read counts for copy-number calling (COBALT). The calls themselves are made inside ShortVariants, between
    // phasing (SHAPEIT) and Dioscuri, which reads them.
    ch_cobalt = channel.empty()
    if ( params.run.CNV.toString().toBoolean() ){
        CNVs( ch_input_bams, ch_calling_vcf, ch_fasta, ch_fai, ch_dict )
        ch_cobalt = CNVs.out.cobalt
    }

    // Variant calling (with CNV / LOH calling when run.CNV)
    if ( params.run.ShortVariants.toString().toBoolean() ){
        ShortVariants( ch_calling_vcf, ch_input_bams, fasta, fai, ch_cobalt )
    }


    // SV calling 

    // PostQC: PTATO_POSTQC runs at the end of ShortVariants (params.run.PostQC)




    // The thresholds file used for this run, next to the software versions
    channel.fromPath( params.thresholds_ini )
        .collectFile( name: "${params.run_id}.thresholds.ini", storeDir: "${params.out_dir}/log" )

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


// Start-up check of the samplesheet rows. Stops before any task runs, with one message that lists every problem.
def checkSamplesheet(rows) {
    def bams = rows.findAll { row -> row[0].file_type == 'bam' }
    def vcfs = rows.findAll { row -> row[0].file_type == 'vcf' }
    def problems = []
    // only bam and vcf rows are used: any other row would be dropped without a word
    def other = rows.findAll { row -> !(row[0].file_type in [ 'bam', 'vcf' ]) }
    if ( other ) {
        problems << "only file_type bam and vcf are supported; found: " + other.collect { row -> "${row[0].id} (${row[0].file_type})" }.join(', ')
    }
    if ( vcfs.size() != 1 ) {
        problems << "expected exactly 1 VCF row (file_type vcf), found ${vcfs.size()}"
    }
    def normals = bams.findAll { row -> row[0].sample_type == 'normal' }
    if ( normals.size() != 1 ) {
        def names = normals.collect { row -> row[0].id }.join(', ')
        problems << "expected exactly 1 normal BAM (sample_type normal), found ${normals.size()}${names ? ': ' + names : ''}"
    }
    if ( vcfs.size() == 1 ) {
        def vcf_row = vcfs[0]
        if ( vcf_row[0].id != params.run_id ) {
            problems << "the VCF row's sample name ('${vcf_row[0].id}') must equal run_id ('${params.run_id}'): the SMuRF step names its output files after both"
        }
        def in_header = vcfSampleNames(vcf_row[1])
        def missing = bams.collect { row -> row[0].id }.findAll { id -> !(id in in_header) }
        if ( missing ) {
            problems << "BAM sample(s) not found in the VCF header: ${missing.join(', ')} (names must match the VCF sample columns exactly)"
        }
    }
    if ( problems ) {
        error( "Samplesheet ${params.input} failed the start-up check:\n  - " + problems.join("\n  - ") )
    }
}

// Sample names from the #CHROM line of a (bgzipped) VCF. Only the header is read.
def vcfSampleNames(vcf) {
    def names = []
    vcf.withInputStream { raw ->
        def stream = vcf.name.endsWith('.gz') ? new java.util.zip.GZIPInputStream(raw) : raw
        def reader = new BufferedReader(new InputStreamReader(stream))
        // lazy stream: stops reading at the #CHROM line
        def line = reader.lines().filter { l -> l.startsWith('#CHROM') }.findFirst().orElse(null)
        if ( line != null ) {
            names = line.tokenize('\t').drop(9)
        }
    }
    return names
}

// Start-up check: resources.config builds the resource paths from resource_dir when the pipeline's configs are read,
// before -c run.config. A resource_dir set in run.config would change nothing (the run would use the profile's
// resources), so stop and say how to set it.
def checkResourceDir() {
    if ( "${params.resource_dir}" != "${params.resource_dir_used}" ) {
        error( "resource_dir was set to '${params.resource_dir}' after the resource paths were built from '${params.resource_dir_used}' " +
               "(a run.config is read too late for it). Pass --resource_dir on the command line or set it in a profile." )
    }
}

// Start-up check of thresholds.ini: readable, and the values PTATO uses now are present.
def checkThresholds() {
    def ini = params.read_thresholds.call(params.thresholds_ini)
    def required = [ PTATO: [ 'dioscuri_min_precision' ] ]
    if ( params.run.ResolveomeFilter.toString().toBoolean() ) {
        required.ResolveOME = [ 'median_vaf_min', 'median_vaf_inclusive', 'sd_bpstart_min', 'min_alt_reads_strand',
                                'base_quality', 'mapping_quality' ]
    }
    def missing = required.collectMany { section, keys -> keys.findAll { key -> !ini[section]?.get(key) }.collect { key -> "[${section}] ${key}" } }
    if ( missing ) {
        error( "thresholds file ${params.thresholds_ini} lacks: ${missing.join(', ')}" )
    }
    if ( !params.dioscuri_cnv_table && !params.run.CNV.toString().toBoolean() ) {
        log.warn "Neither run.CNV nor dioscuri_cnv_table: Dioscuri runs without copy-number / LOH regions. Cells with copy-number changes or LOH need them (they bias the artefact model and the PASS calls otherwise)."
    }
    log.info "Thresholds : ${params.thresholds_ini} ([PTATO] dioscuri_override = ${ini.PTATO.dioscuri_override ?: 'True'}, dioscuri_min_precision = ${ini.PTATO.dioscuri_min_precision})"
}
