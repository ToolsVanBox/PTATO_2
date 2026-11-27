// Exclude-list flags on the batch VCF that goes into SMuRF (decided 2026-11-27): every record split into its ALT alleles
// and left-aligned against the reference (bcftools norm), then matched against the lists (bin/annotate_exclude_lists.sh):
//   MIDDELKAMP_RECURRENT_INDEL, CRITICAL_MASS_RECURRENT_INDEL  indel position BEDs: excludeIndels.R sets PTAprob 1
//   GATK_1000G_PON                                           GATK panel of normals (SNV allele / indel position):
//                                                            not PASS via thresholds.ini [PTATO] fail_info_flags
// Record-level INFO flags; records, FILTER and genotypes unchanged (record count checked). SMuRF passes the flags on to
// the per-cell candidates as it does INFO/GNOMAD_COMMON.
process ANNOTATE_EXCLUDE_LISTS {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(vcf), path(tbi)
    path(fasta)
    path(fai)
    path(lists, stageAs: 'lists/*')     // the list files and their .tbi indexes
    val(specs)                           // [ "FLAG:KIND:<file name>", ... ]

    output:
    tuple val(meta), path("*.vcf.gz")    , emit: vcf
    tuple val(meta), path("*.vcf.gz.tbi"), emit: tbi
    path "versions.yml"                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}.excl"
    def spec_args = specs.collect { s -> def p = s.tokenize(':'); "${p[0]}:${p[1]}:lists/${p[2]}" }.join(' ')
    """
    annotate_exclude_lists.sh $vcf $fasta ${prefix}.vcf.gz ${spec_args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.excl"
    """
    echo | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: stub
    END_VERSIONS
    """
}
