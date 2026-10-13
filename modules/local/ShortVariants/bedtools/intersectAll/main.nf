process intersectAll {
  tag {"bedtoolsIntersectAll ${sample_id}"}
  label 'bedtoolsIntersectAll'
  label 'bedtools_2_30_0_intersectAll'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/biocontainers/' + params.containers.bedtools :
        'biocontainers/' + params.containers.bedtools }"

  input:
    tuple( val(donor_id), val(sample_id), path(bed), path(closest_feature_beds), path(intersect_feature_beds) )

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.features.bed"), emit: features_bed)

  script:
    def args = task.ext.args ?: ''
    b1 = closest_feature_beds ? ' -b ' + closest_feature_beds.join(' -b ') : ''
    b2 = intersect_feature_beds ? ' -b ' + intersect_feature_beds.join(' -b ') : ''
    """
    host=\$(hostname)
    echo \${host}
    names=''
    regex=".+\\.([A-Z]+).groupby.bed"
    for feature in ${b1} ${b2}; do
      if [[ \$feature =~ \$regex ]]; then
        name="\${BASH_REMATCH[1]}"
        names=\$names' '\$name
      fi
    done

    bedtools \
    intersect \
    -a ${bed} \
    ${b1} \
    ${b2} \
    -names \${names} \
    ${args} \
    > ${sample_id}.features.bed
    """

  stub:
    """
    touch ${sample_id}.features.bed
    """
}
