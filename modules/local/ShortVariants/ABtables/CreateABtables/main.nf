process createABtable {
  tag {"createABtable ${sample_id} ${chrom}"}
  label 'createABtable'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

  input:
    tuple( val(donor_id), val(sample_id), val(chrom), path(phased_vcf), path(phased_tbi), path(germline_vcf), path(germline_tbi), path(somatic_vcf), path(somatic_tbi) )

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}_${chrom}.abtable.txt"), emit: ab_table)

  script:
    """
    host=\$(hostname)
    echo \${host}

    R --slave --file=/scripts/R/ABscript.R --args ${somatic_vcf} ${germline_vcf} ${phased_vcf} ${chrom} ${sample_id}_${chrom}.abtable.txt ${params.ref_genome}
    """

  stub:
    """
    touch ${sample_id}_${chrom}.abtable.txt
    """
}
