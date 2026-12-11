// Dioscuri batch report: one summary for all cells of a run, from the per-cell qc.tsv files (dioscuri_batch.py in
// the Dioscuri image). Overview with the cells to look at, metric panels, per-cell table; the per-cell QC reports
// stay as they are. Published as qc/dioscuri/<run>.dioscuri.batch.{pdf,tsv,metrics.tsv}.
process DIOSCURI_BATCH_REPORT {
  tag "${run_id}"
  label 'process_low'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.dioscuri :
        params.artifact_registry_path + '/' + params.containers.dioscuri }"

  input:
    tuple val(run_id), path(qc_tsvs, stageAs: 'qc/*')

  output:
    tuple val(run_id), path("${run_id}.dioscuri.batch.pdf"), path("${run_id}.dioscuri.batch.tsv"), path("${run_id}.dioscuri.batch.metrics.tsv"), emit: report

  script:
    """
    MPLCONFIGDIR=\$PWD/.mpl python /dioscuri/dioscuri_batch.py --dir qc -o ${run_id} --name ${run_id}
    """
  stub:
    """
    touch ${run_id}.dioscuri.batch.pdf ${run_id}.dioscuri.batch.tsv ${run_id}.dioscuri.batch.metrics.tsv
    """
}
