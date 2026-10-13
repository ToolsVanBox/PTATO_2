process mergeABtable {
  tag {"mergeABtable ${sample_id}"}
  label 'mergeABtable'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

  input:
    tuple( val(donor_id), val(sample_id), path(ab_tables) )

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.abtable.txt"), emit: ab_table )

  script:
    """
    header=true
    for ab_table in ${ab_tables}; do
      if \$header; then
        cat \$ab_table > ${sample_id}.abtable.txt
      else
        cat \$ab_table | tail -n+2 >> ${sample_id}.abtable.txt
      fi
      header=false
    done
    """

  stub:
    """
    touch ${sample_id}.abtable.txt
    """
}
