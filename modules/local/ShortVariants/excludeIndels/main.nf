process excludeIndels {
  tag {"excludeIndels ${sample_id}"}
  label 'excludeIndels'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"
        
  input:
    tuple( val(donor_id), val(sample_id), path(indels_vcf), path(indels_tbi), path(context_bed), path(exclude_vcf) )

  output:
  tuple( val(donor_id), val(sample_id), path("${sample_id}.indels.ptato.vcf"), emit: ptato_vcf )


  script:
    """
    host=\$(hostname)
    echo \${host}

    R --slave --file=/scripts/R/excludeIndels.R --args ${indels_vcf} ${context_bed} ${exclude_vcf} ${sample_id}.indels.ptato.vcf
    """

  stub:
    """
    touch ${sample_id}.indels.ptato.vcf
    """
}
