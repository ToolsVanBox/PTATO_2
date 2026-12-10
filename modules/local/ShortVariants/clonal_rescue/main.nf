// Clonal rescue (bin/ptato_clonal_rescue.py): SNVs that are PASS in >= clonal_rescue_min_anchors cells of the batch are
// marked INFO/PTATO_CLONAL_RESCUE in the complete annotated VCF of every other cell with enough variant reads. The
// filtered (PASS) VCFs do not change. Standard-library Python, run in the SMuRF image.
process PTATO_CLONAL_RESCUE {
  tag "${run_id}"
  label 'process_low'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.smurf :
        params.artifact_registry_path + '/' + params.containers.smurf }"

  input:
    tuple val(run_id), path(annotated_vcfs), path(smurf_vcf), path(smurf_tbi)
  output:
    tuple val(run_id), path("rescued/*.snvs.ptato.annotated.vcf"), emit: annotated
    tuple val(run_id), path("${run_id}.clonal_rescue.tsv"), emit: summary
  script:
    // ext.args: thresholds.ini [PTATO] clonal_rescue_min_anchors / _min_reads / _cell_filters
    def vcfs_csv = [ annotated_vcfs ].flatten().join(',')
    def args = task.ext.args ?: ''
    """
    ptato_clonal_rescue.py --smurf ${smurf_vcf} --vcfs ${vcfs_csv} --out-dir rescued \\
        --summary ${run_id}.clonal_rescue.tsv ${args}
    """
  stub:
    """
    mkdir rescued
    for v in ${[ annotated_vcfs ].flatten().join(' ')}; do touch rescued/\$v; done
    touch ${run_id}.clonal_rescue.tsv
    """
}
