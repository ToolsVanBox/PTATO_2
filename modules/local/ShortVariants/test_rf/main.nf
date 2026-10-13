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
    tuple( val(donor_id), val(sample_id), path("${sample_id}.snvs.ptato.vcf"), emit: ptato_vcf )

  script:
    """
    host=\$(hostname)
    echo \${host}

    R --slave --file=/scripts/R/test_randomforest.R --args ${rf_rds} ${rf_table} ${somatic_vcf} ${sample_id}.snvs.ptato.vcf
    """

  stub:
    """
    touch ${sample_id}.snvs.ptato.vcf
    """
}
