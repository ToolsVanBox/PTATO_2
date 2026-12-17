// PostQC report: one section per cell plus a batch overview (bin/ptato_postqc.py). Python with numpy and matplotlib:
// the Dioscuri image, as for the CNV modules.
process PTATO_POSTQC {
  tag "${run_id}"
  label 'process_low'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.dioscuri :
        params.artifact_registry_path + '/' + params.containers.dioscuri }"

  input:
    tuple val(run_id), path(cell_files, stageAs: 'in/*'), path(germline_vcf), path(germline_tbi)
    val(normal_ids)
    path(thresholds)
    path(signatures)
    path(cnv_regions, stageAs: 'cnv/*')
  output:
    tuple val(run_id), path("${run_id}.post.qcreport.pdf"), path("${run_id}.post.qcreport.txt"), emit: report
  script:
    def normals = [ normal_ids ].flatten().join(',')
    // refit set (params.signature_set) and the extra candidate artefact signatures of thresholds.ini [Signatures]
    def extra = ( params.read_thresholds.call(params.thresholds_ini).Signatures ?: [:] ).extra_artefacts ?: ''
    def sig = signatures ? "--signatures ${signatures} --signature-names ${params.signature_names.call(params.thresholds_ini, params.signature_set).join(',')}" +
                           ( extra ? " --extra-artefacts ${extra}" : '' ) : ''
    def regions = cnv_regions ? "--cnv-regions ${cnv_regions}" : ''
    """
    export MPLCONFIGDIR=\$PWD/.mpl
    ptato_postqc.py --dir in --run ${run_id} --out ${run_id}.post.qcreport --thresholds ${thresholds} \\
        --germline-vcf ${germline_vcf} --normal-sample ${normals} ${sig} ${regions}
    """
  stub:
    """
    touch ${run_id}.post.qcreport.pdf ${run_id}.post.qcreport.txt
    """
}
