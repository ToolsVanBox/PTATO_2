process ptatoFilter {
  tag {"ptatoFilter ${sample_id}"}
  label 'ptatoFilter'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

  input:
    tuple( val(donor_id), val(sample_id), path(ptaprob_cutoff), path(ptato_vcf), path(ptato_tbi), path(walker_vcf), path(walker_tbi))

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.snvs.ptato.filtered.vcf"), emit: ptatofilter_out)

  script:
    // ext.args: the WS below which Walker contradicts a call (thresholds.ini [PTATO] walker_contradicted_ws)
    def args = task.ext.args ?: ''
    """
    ptatoFilter.R ${ptato_vcf} ${walker_vcf} ${ptaprob_cutoff} ${sample_id}.snvs.ptato.filtered.vcf ${args}
    """
  stub:
    """
    touch ${sample_id}.snvs.ptato.filtered.vcf
    """
}
