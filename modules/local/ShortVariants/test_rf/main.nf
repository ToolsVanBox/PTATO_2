process test_snv_rf {
  tag {"test_snv_rf ${sample_id}"}
  label 'test_snv_rf'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

  input:
    tuple( val(donor_id), val(sample_id), path(somatic_vcf), path(somatic_tbi), path(rf_table) )
    path( rf_rds )
  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.snvs.ptato.vcf.gz"), path("${sample_id}.snvs.ptato.vcf.gz.tbi"), emit: ptato_vcf )

  script:
    // + the BSgenome and thresholds.ini [PTATO] sbs57_min_homopolymer: INFO/HOMOPOLYMER_LEN, INFO/SBS57_CANDIDATE
    def args = task.ext.args ?: ''
    """
    test_randomforest.R ${rf_rds} ${rf_table} ${somatic_vcf} ${sample_id}.snvs.ptato.vcf ${params.ref_genome} ${args}
    bgzip_tabix.R ${sample_id}.snvs.ptato.vcf      # bgzip + index here (was a separate task)
    """
  stub:
    """
    touch ${sample_id}.snvs.ptato.vcf.gz ${sample_id}.snvs.ptato.vcf.gz.tbi
    """
}
