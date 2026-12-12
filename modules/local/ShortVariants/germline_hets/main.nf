// Germline heterozygous SNVs for the germline path (SHAPEIT -> AB tables, Dioscuri gHets, CNV BAF): bin/germline_hets.sh,
// one bcftools pass, bgzipped + indexed (2026-12-12). Replaces GERMLINE_BIALLELIC_SNVS -> SnpSift -> bgzip/tabix (three
// tasks) with the same records. Normally ANNOTATE_BATCH_VCF writes this file in its own task; this process is for runs
// without that step (annotate_single_pass = false, or no gnomAD marker and no exclude lists).
process GERMLINE_HETS {
  tag "${meta.id}"
  label 'germline_hets'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

  input:
    tuple val(meta), path(vcf), path(tbi)
    val(normal_ids)

  output:
    tuple val(meta), path("${meta.id}.germline.vcf.gz"), path("${meta.id}.germline.vcf.gz.tbi"), emit: vcf

  script:
    def normals = [ normal_ids ].flatten().findAll { n -> n }
    if ( !normals ) { error "GERMLINE_HETS: no normal sample" }
    def mode = params.germline_biallelic_snvs.toString().toBoolean() ? 'biallelic' : 'all'
    """
    germline_hets.sh ${vcf} ${meta.id}.germline.vcf.gz ${task.cpus} ${mode} ${normals.join(' ')}
    """
  stub:
    """
    echo | gzip > ${meta.id}.germline.vcf.gz
    touch ${meta.id}.germline.vcf.gz.tbi
    """
}
