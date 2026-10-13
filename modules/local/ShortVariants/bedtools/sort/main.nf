process sort {
  tag {"bedtoolsSort ${sample_id}"}
  label 'bedtoolsSort'
  label 'bedtools_2_30_0_sort'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/biocontainers/' + params.containers.bedtools :
        'biocontainers/' + params.containers.bedtools }"
        
  input:
    tuple( val(donor_id), val(sample_id), path(bed))

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.sorted.bed"), emit: sorted_bed)

  script:
    def args = task.ext.args ?: ''
    """
    host=\$(hostname)
    echo \${host}

    bedtools \
    sort \
    -i ${bed} \
    ${args} \
    > ${sample_id}.sorted.bed
    """

  stub:
    """
    touch ${sample_id}.sorted.bed
    """
}
