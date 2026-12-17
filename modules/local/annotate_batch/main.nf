// gnomAD marker (INFO/GNOMAD_COMMON) and exclude-list flags on the batch VCF in ONE pass over the genotypes
// (params.annotate_single_pass; the two separate steps BCFTOOLS_ANNOTATE_GNOMAD and ANNOTATE_EXCLUDE_LISTS are the default
// until this is checked on real data). Same keys and header lines as the two steps; see bin/annotate_batch_vcf.sh.
// Either part can be left out: no gnomAD resource ([] [] given), or no lists (empty lists and specs).
// With normal sample ids (germline_normals; params.germline_filter = 'bcftools', the default) the same task also writes
// the germline het VCF from the annotated VCF (bin/germline_hets.sh; 2026-12-12): the three germline tasks
// GERMLINE_BIALLELIC_SNVS -> SnpSift -> bgzip/tabix are no longer needed.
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
    val(germline_normals)                // normal sample id(s) for the germline het VCF; [] = not written

    output:
    // *.annotated.*: the prefix ends in .annotated (default and modules.config); keeps the germline VCF out of these
    tuple val(meta), path("*.annotated.vcf.gz")    , emit: vcf
    tuple val(meta), path("*.annotated.vcf.gz.tbi"), emit: tbi
    tuple val(meta), path("${meta.id}.germline.vcf.gz"), path("${meta.id}.germline.vcf.gz.tbi"), optional: true, emit: germline
    path "versions.yml"                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}.annotated"
    def gnomad_arg = gnomad ? gnomad.name : '-'
    def spec_args = specs.collect { s -> def p = s.tokenize(':'); "${p[0]}:${p[1]}:lists/${p[2]}" }.join(' ')
    def normals = [ germline_normals ].flatten().findAll { n -> n }
    def mode = params.germline_biallelic_snvs.toString().toBoolean() ? 'biallelic' : 'all'
    def germline = normals ? "germline_hets.sh ${prefix}.vcf.gz ${meta.id}.germline.vcf.gz ${task.cpus} ${mode} ${normals.join(' ')}" : ''
    """
    annotate_batch_vcf.sh $vcf ${prefix}.vcf.gz $fasta $gnomad_arg ${task.cpus} ${spec_args}
    ${germline}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.annotated"
    def germline = [ germline_normals ].flatten().findAll { n -> n } ? "echo | gzip > ${meta.id}.germline.vcf.gz; touch ${meta.id}.germline.vcf.gz.tbi" : ''
    """
    echo | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    ${germline}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: stub
    END_VERSIONS
    """
}
