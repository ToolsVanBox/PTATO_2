process groupby {
  tag {"bedtoolsGroupby ${sample_id} ${feature_id}"}
  label 'bedtoolsGroupby'
  label 'bedtools_2_30_0_groupby'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/biocontainers/' + params.containers.bedtools :
        'biocontainers/' + params.containers.bedtools }"
        
  input:
    tuple( val(donor_id), val(sample_id), val(feature_id), path(bed), val(groupby_params) )

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.${feature_id}.groupby.bed"), emit: feature_groupby_bed)

  script:
    def args = task.ext.args ?: ''
    """
    host=\$(hostname)
    echo \${host}

    bedtools \
    groupby \
    -i ${bed} \
    ${groupby_params} \
    ${args} \
    > ${sample_id}.${feature_id}.groupby.bed
    """

  stub:
    """
    touch ${sample_id}.${feature_id}.groupby.bed
    """
}
