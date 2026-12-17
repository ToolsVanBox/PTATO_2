process ptatoFilter {
  tag {"ptatoFilter ${sample_id}"}
  label 'ptatoFilter'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

  input:
    tuple( val(donor_id), val(sample_id), path(ptaprob_cutoff), path(ptato_vcf), path(ptato_tbi), path(dioscuri_vcf), path(dioscuri_tbi))

  output:
    // bgzipped + indexed here (bin/bgzip_tabix.R; was a separate task each)
    tuple( val(donor_id), val(sample_id), path("${sample_id}.snvs.ptato.filtered.vcf.gz"), path("${sample_id}.snvs.ptato.filtered.vcf.gz.tbi"), emit: ptatofilter_out)
    // every candidate with the PTATO / Dioscuri annotation (the filtered VCF is its PASS subset). Kept plain as well:
    // clonal rescue rewrites it; without clonal rescue the .gz copy is the published complete VCF.
    tuple( val(donor_id), val(sample_id), path("${sample_id}.snvs.ptato.annotated.vcf"), emit: annotated)
    tuple( val(donor_id), val(sample_id), path("${sample_id}.snvs.ptato.annotated.vcf.gz"), path("${sample_id}.snvs.ptato.annotated.vcf.gz.tbi"), emit: annotated_gz)

  script:
    // PASS: Dioscuri decides the calls it classes supported / contradicted (outside copy-number regions), PTAprob <=
    // the cutoff the rest (bin/functions/dioscuri.R). ext.args: thresholds.ini [PTATO] dioscuri_override,
    // dioscuri_purity_warn, known_variant_info, fail_info_flags
    def args = task.ext.args ?: ''
    """
    ptatoFilter.R ${ptato_vcf} ${dioscuri_vcf} ${ptaprob_cutoff} ${sample_id}.snvs.ptato.filtered.vcf ${args} ${sample_id}.snvs.ptato.annotated.vcf ${params.ref_genome}
    bgzip_tabix.R ${sample_id}.snvs.ptato.filtered.vcf ${sample_id}.snvs.ptato.annotated.vcf
    """
  stub:
    """
    touch ${sample_id}.snvs.ptato.annotated.vcf
    for f in ${sample_id}.snvs.ptato.filtered.vcf ${sample_id}.snvs.ptato.annotated.vcf; do touch \$f.gz \$f.gz.tbi; done
    """
}
