process bgzip {
  tag {"bgzip ${sample_id}"}
  label 'bgzip'
  label 'bgzip_1_15'
  
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/biocontainers/' + params.containers.htslib :
        'biocontainers/' + params.containers.htslib }"

  input:
    tuple( val(donor_id), val(sample_id), path(vcf) )

  output:
    tuple( val(donor_id), val(sample_id), path("${vcf}.gz"), emit: vcf_gz)

  script:
    def args = task.ext.args ?: ''
    """
    host=\$(hostname)
    echo \${host}

    bgzip -c ${vcf} ${args} > ${vcf}.gz
    """

  stub:
    """
    touch ${vcf}.gz
    """
}
