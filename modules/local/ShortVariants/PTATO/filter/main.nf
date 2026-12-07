process ptatoFilter {
  tag {"ptatoFilter ${sample_id}"}
  label 'ptatoFilter'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

  input:
    tuple( val(donor_id), val(sample_id), path(ptaprob_cutoff), path(ptato_vcf), path(ptato_tbi), path(dioscuri_vcf), path(dioscuri_tbi))

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.snvs.ptato.filtered.vcf"), emit: ptatofilter_out)
    // every candidate with the PTATO / Dioscuri annotation (the filtered VCF is its PASS subset)
    tuple( val(donor_id), val(sample_id), path("${sample_id}.snvs.ptato.annotated.vcf"), emit: annotated)

  script:
    // PASS: Dioscuri decides the calls it classes supported / contradicted (outside copy-number regions), PTAprob <=
    // the cutoff the rest (bin/functions/dioscuri.R). ext.args: thresholds.ini [PTATO] dioscuri_override,
    // dioscuri_purity_warn, known_variant_info, fail_info_flags
    def args = task.ext.args ?: ''
    """
    ptatoFilter.R ${ptato_vcf} ${dioscuri_vcf} ${ptaprob_cutoff} ${sample_id}.snvs.ptato.filtered.vcf ${args} ${sample_id}.snvs.ptato.annotated.vcf ${params.ref_genome}
    """
  stub:
    """
    touch ${sample_id}.snvs.ptato.filtered.vcf ${sample_id}.snvs.ptato.annotated.vcf
    """
}
