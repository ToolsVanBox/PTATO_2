process createABtable {
  tag {"createABtable ${sample_id} ${chrom}"}
  label 'createABtable'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

  input:
    tuple( val(donor_id), val(sample_id), val(chrom), path(phased_vcf), path(phased_tbi), path(germline_vcf), path(germline_tbi), path(somatic_vcf), path(somatic_tbi) )
    val(normal_ids)

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}_${chrom}.abtable.txt"), emit: ab_table)

  script:
    // params.ab_phase_source: 'cell' (each cell's own phased genotypes, as random forest v1.0.0 was trained) or 'normal'
    def normal = [ normal_ids ].flatten().findAll { n -> n }
    if ( params.ab_phase_source == 'normal' && !normal ) { error "ab_phase_source = 'normal' needs a normal sample" }
    def phase = params.ab_phase_source == 'normal' ? normal[0] : ''
    """
    ABscript.R ${somatic_vcf} ${germline_vcf} ${phased_vcf} ${chrom} ${sample_id}_${chrom}.abtable.txt ${params.ref_genome} ${phase}
    """
  stub:
    """
    touch ${sample_id}_${chrom}.abtable.txt
    """
}
