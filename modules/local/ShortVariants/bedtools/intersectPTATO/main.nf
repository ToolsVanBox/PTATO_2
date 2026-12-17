process intersectPTATO {
  tag {"bedtoolsIntersectPTATO ${donor_id}"}
  label 'bedtoolsIntersectPTATO'
  label 'bedtools_2_30_0_intersectPTATO'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/biocontainers/' + params.containers.bedtools :
        'biocontainers/' + params.containers.bedtools }"

  input:
    tuple( val(donor_id), val(sample_id), path(input_vcf), path(input_tbi), val(ptato_snvs_sample_ids), path(ptato_snvs_vcfs), path(ptato_snvs_tbis), val(ptato_indels_sample_ids), path(ptato_indels_vcfs), path(ptato_indels_tbis) )

  output:
    tuple( val(donor_id), val(donor_id), path("${donor_id}.ptato.intersect.vcf"), emit: ptato_intersect_vcf)

  script:
    def args = task.ext.args ?: ''
    b1 = ptato_snvs_vcfs ? ' -b ' + [ ptato_snvs_vcfs ].flatten().join(' -b ') : ''    // [ ].flatten(): one cell gives a single path, not a list
    b2 = ptato_indels_vcfs ? ' -b ' + [ ptato_indels_vcfs ].flatten().join(' -b ') : ''
    """
    bedtools \
    intersect \
    -a ${input_vcf} \
    ${b1}\
    ${b2}\
    ${args} \
    > ${donor_id}.ptato.intersect.vcf
    """
  stub:
    """
    touch ${donor_id}.ptato.intersect.vcf
    """
}
