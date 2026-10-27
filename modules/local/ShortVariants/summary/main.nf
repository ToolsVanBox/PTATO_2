// One table per batch: per cell the SMuRF calls, the PTATO cutoff and the PASS calls (bin/ptato_summary.py, phase B3).
// Standard-library Python, run in the SMuRF image.
process PTATO_SUMMARY {
  tag "${run_id}"
  label 'process_low'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.smurf :
        params.artifact_registry_path + '/' + params.containers.smurf }"

  input:
    tuple val(run_id), val(sample_ids), path(smurf_vcfs), path(snv_vcfs), path(cutoffs), path(indel_vcfs)
  output:
    tuple val(run_id), path("${run_id}.ptato_summary.tsv"), emit: summary
  script:
    // comma-separated, in the same cell order; [ x ].flatten() also covers a batch with one cell (not a list)
    def samples_csv = [ sample_ids ].flatten().join(',')
    def smurf_csv = [ smurf_vcfs ].flatten().join(',')
    def snv_csv = [ snv_vcfs ].flatten().join(',')
    def cutoff_csv = [ cutoffs ].flatten().join(',')
    def indel_csv = [ indel_vcfs ].flatten().join(',')
    """
    ptato_summary.py --run ${run_id} --samples ${samples_csv} --smurf ${smurf_csv} --snv ${snv_csv} \\
        --cutoff ${cutoff_csv} --indel ${indel_csv} --out ${run_id}.ptato_summary.tsv
    """
  stub:
    """
    printf 'cell\\tsmurf_snv\\n' > ${run_id}.ptato_summary.tsv
    """
}
