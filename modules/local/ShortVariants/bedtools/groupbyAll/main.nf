process groupbyAll {
  tag {"bedtoolsGroupbyAll ${sample_id}"}
  label 'bedtoolsGroupbyAll'
  label 'bedtools_2_30_0_groupbyAll'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/biocontainers/bedtools:2.30.0--h468198e_3':
        'biocontainers/bedtools:2.30.0--h468198e_3' }"

  input:
    tuple( val(donor_id), val(sample_id), path(bed))

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.features.groupby.bed"), emit: feature_groupby_bed)

  script:
    def args = task.ext.args ?: ''
    """
    host=\$(hostname)
    echo \${host}

    bedtools \
    groupby \
    -i ${bed} \
    ${args} \
    > ${sample_id}.features.groupby.bed
    """

  stub:
    """
    touch ${sample_id}.features.groupby.bed
    """
}
