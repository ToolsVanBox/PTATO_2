process intersect {
  tag {"bedtoolsIntersect ${sample_id} ${feature_id}"}
  label 'bedtoolsIntersect'
  label 'bedtools_2_30_0_intersect'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/biocontainers/' + params.containers.bedtools :
        'biocontainers/' + params.containers.bedtools }"
        
  input:
    tuple( val(donor_id), val(sample_id), path(bed), val(feature_id), path(feature_bed), val(merge_params) )

  output:
    tuple( val(donor_id), val(sample_id), val(feature_id), path("${sample_id}.${feature_id}.bed"), val(merge_params), emit: feature_bed)

  script:
    def args = task.ext.args ?: ''
    """
    host=\$(hostname)
    echo \${host}

    bedtools \
    intersect \
    -a ${bed} \
    -b ${feature_bed} \
    ${args} \
    > ${sample_id}.${feature_id}.bed
    """

  stub:
    """
    touch ${sample_id}.${feature_id}.bed
    """
}
