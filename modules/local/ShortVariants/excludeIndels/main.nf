process excludeIndels {
  tag {"excludeIndels ${sample_id}"}
  label 'excludeIndels'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"
        
  input:
    // list_flags: INFO flags of the indel exclude lists (set by ANNOTATE_EXCLUDE_LISTS), comma-separated, '-' = none
    tuple( val(donor_id), val(sample_id), path(indels_vcf), path(indels_tbi), path(context_bed), val(list_flags) )

  output:
  tuple( val(donor_id), val(sample_id), path("${sample_id}.indels.ptato.vcf.gz"), path("${sample_id}.indels.ptato.vcf.gz.tbi"), emit: ptato_vcf )


  script:
    """
    excludeIndels.R ${indels_vcf} ${context_bed} ${list_flags} ${sample_id}.indels.ptato.vcf
    bgzip_tabix.R ${sample_id}.indels.ptato.vcf    # bgzip + index here (was a separate task)
    """
  stub:
    """
    touch ${sample_id}.indels.ptato.vcf.gz ${sample_id}.indels.ptato.vcf.gz.tbi
    """
}
