process ptatoCutoff {
  tag {"ptatoCutoff ${sample_id}"}
  label 'ptatoCutoff'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

  input:
    tuple( val(donor_id), val(sample_id), path(ptato_vcf), path(ptato_tbi), path(dioscuri_vcf), path(dioscuri_tbi))

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.ptatotable.txt"), path("${sample_id}.ptaprobcutoff.txt"), emit: ptatofilter_out)
    tuple( val(donor_id), val(sample_id), path("${sample_id}.ptatocosine.tsv"), optional: true, emit: cosine)

  script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    """
    ptatoCutoff.R ${ptato_vcf} ${dioscuri_vcf} ${params.ref_genome} ${args} ${sample_id}.ptatotable.txt ${args2} > ${sample_id}.ptaprobcutoff.txt
    """
  stub:
    """
    touch ${sample_id}.ptatotable.txt ${sample_id}.ptatocosine.tsv
    echo "0.5 NA NA" > ${sample_id}.ptaprobcutoff.txt
    """
}
