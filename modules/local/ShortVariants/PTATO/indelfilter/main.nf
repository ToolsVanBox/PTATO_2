// Indel PTATO filter, ported from PTATO v1 (NextflowModules/Utils/ptatoFilter.nf, ptatoIndelFilter): keeps the indels
// with PTAprob <= 0.5 from excludeIndels (PTAprob 1 = on the indel exclude list or a C/T insertion of 5+ bases).
process ptatoIndelFilter {
  tag {"ptatoIndelFilter ${sample_id}"}
  label 'ptatoIndelFilter'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

  input:
    tuple( val(donor_id), val(sample_id), path(vcf), path(tbi) )

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.indels.ptato.filtered.vcf"), emit: ptatofilter_out)

  script:
    // ext.args: the INFO key of known population variants (thresholds.ini [PTATO] known_variant_info)
    def args = task.ext.args ?: ''
    """
    ptatoIndelFilter.R ${vcf} ${sample_id}.indels.ptato.filtered.vcf ${args}
    """

  stub:
    """
    touch ${sample_id}.indels.ptato.filtered.vcf
    """
}
