process tabix {
  tag {"tabix ${sample_id}"}
  label 'tabix'
  label 'tabix_1_15'
  
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/biocontainers/htslib:1.15--h9753748_0':
        'biocontainers/htslib:1.15--h9753748_0' }"
  input:
    tuple( val(donor_id), val(sample_id), path(vcf_gz) )
  output:
    tuple( val(donor_id), val(sample_id), path( "${vcf_gz}" ), path("${vcf_gz}.tbi"), emit: tbi )

  script:
    def args = task.ext.args ?: ''
    """
    host=\$(hostname)
    echo \${host}
    
    tabix ${args} ${vcf_gz}
    
    cp -L ${vcf_gz} blaat && rm ${vcf_gz} && mv blaat ${vcf_gz}
    """

  stub:
    """
    cp -L ${vcf_gz} blaat && rm ${vcf_gz} && mv blaat ${vcf_gz}
    touch ${vcf_gz}.tbi
    """
}
