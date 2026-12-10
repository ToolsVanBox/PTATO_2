// gnomAD marker (INFO/GNOMAD_COMMON) and exclude-list flags on the batch VCF in ONE pass over the genotypes
// (params.annotate_single_pass; the two separate steps BCFTOOLS_ANNOTATE_GNOMAD and ANNOTATE_EXCLUDE_LISTS are the default
// until this is checked on real data). Same keys and header lines as the two steps; see bin/annotate_batch_vcf.sh.
// Either part can be left out: no gnomAD resource ([] [] given), or no lists (empty lists and specs).
process ANNOTATE_BATCH_VCF {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(vcf), path(tbi)
    path(fasta)
    path(fai)
    path(gnomad)                         // [] without the gnomAD marker
    path(gnomad_tbi)
    path(lists, stageAs: 'lists/*')     // the exclude list files and their .tbi indexes ([] without lists)
    val(specs)                           // [ "FLAG:KIND:<file name>", ... ]

    output:
    tuple val(meta), path("*.vcf.gz")    , emit: vcf
    tuple val(meta), path("*.vcf.gz.tbi"), emit: tbi
    path "versions.yml"                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}.annotated"
    def gnomad_arg = gnomad ? gnomad.name : '-'
    def spec_args = specs.collect { s -> def p = s.tokenize(':'); "${p[0]}:${p[1]}:lists/${p[2]}" }.join(' ')
    """
    annotate_batch_vcf.sh $vcf ${prefix}.vcf.gz $fasta $gnomad_arg ${task.cpus} ${spec_args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.annotated"
    """
    echo | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: stub
    END_VERSIONS
    """
}
