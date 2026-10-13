process FilterCobalt {
  tag {"FilterCobalt ${normal_sample_id} ${tumor_sample_id}"}
  label 'FilterCobalt'

  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

  input:
    tuple( val(donor_id), val(normal_sample_id), val(tumor_sample_id), path(cobalt_tsv_file) )
    path( centromeres )
    path( cytoband )
    path( pon )

  output:
    tuple( val(donor_id), val(normal_sample_id), val(tumor_sample_id), path("${tumor_sample_id}.readcounts.*"), emit: cobalt_filtered_files)
  
  when:
    task.ext.when == null || task.ext.when

  script:
    """
    host=\$(hostname)
    echo \${host}

    R --slave --file=/scripts/R/filter_cobalt.R --args \
    ${cobalt_tsv_file} \
    ${centromeres} \
    ${cytoband} \
    ${pon} \
    ${params.ref_genome} \
    ${tumor_sample_id} \
    '1000000 0.01 0.99'
    """

  stub:
    """
    touch ${tumor_sample_id}.readcounts.stub.txt
    """
}
