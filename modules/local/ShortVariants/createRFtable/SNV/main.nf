process createSnvRfTable {
  tag {"createSnvRfTable ${sample_id}"}
  label 'createSnvRfTable'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

  input:
    tuple( val(donor_id), val(sample_id), path(ab_table), path(bed) )

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.rftable.rds"), emit: rf_table)

  script:
    """
    host=\$(hostname)
    echo \${host}

    R --slave --file=/scripts/R/create_snv_rf_table.R --args ${ab_table} ${bed} ${donor_id} ${sample_id}.rftable.rds
    """

  stub:
    """
    touch ${sample_id}.rftable.rds
    """
}
