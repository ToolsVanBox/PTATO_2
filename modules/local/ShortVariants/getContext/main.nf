process getContext {
  tag {"getContext ${sample_id}"}
  label 'getContext'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"


  input:
    tuple( val(donor_id), val(sample_id), path(vcf), path(tbi) )

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.context.bed"), emit: bed)

  script:
    """
    host=\$(hostname)
    echo \${host}

    R --slave --file=/scripts/R/get_context.R --args ${vcf} ${sample_id}.context.bed ${params.ref_genome}
    """

  stub:
    """
    touch ${sample_id}.context.bed
    """
}
