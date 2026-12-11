// Copy-number / LOH calling (bin/ptato_cnv.py per cell, bin/ptato_cnv_batch.py per batch). Needs numpy and matplotlib
// only: the Dioscuri image has both.

process PTATO_CNV_CELL {
  tag {"PTATO_CNV_CELL ${cell}"}
  label 'process_low'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.dioscuri :
        params.artifact_registry_path + '/' + params.containers.dioscuri }"

  input:
    tuple( val(donor_id), val(cell), path(cobalt_ratio), path(germline_vcf), path(germline_tbi), path(phased_vcfs, stageAs: 'phased/*') )
    val(normal_ids)
    path(cobalt_pon)
    path(centromeres)

  output:
    tuple( val(donor_id), val(cell), path("${cell}.cnv*"), emit: cnv)

  script:
    def normal = [ normal_ids ].flatten().findAll { n -> n }[0]
    def phased = [ phased_vcfs ].flatten().findAll { f -> f }.collect { f -> "--phased-vcf ${f}" }.join(' ')
    def args = task.ext.args ?: ''
    """
    MPLCONFIGDIR=\$PWD/.mpl ptato_cnv.py --sample ${cell} --out ${cell} \\
      --cobalt ${cobalt_ratio} --pon ${cobalt_pon} --centromeres ${centromeres} \\
      --germline-vcf ${germline_vcf} --normal-sample ${normal} ${phased} --sex ${params.cnv_sex} ${args}
    """
  stub:
    """
    touch ${cell}.cnv.tsv ${cell}.cnv.filtered.tsv ${cell}.cnv.bins.tsv ${cell}.cnv.qc.tsv ${cell}.cnv.pdf
    """
}

process PTATO_CNV_BATCH {
  tag {"PTATO_CNV_BATCH ${donor_id}"}
  label 'process_low'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.dioscuri :
        params.artifact_registry_path + '/' + params.containers.dioscuri }"

  input:
    tuple( val(donor_id), path(cell_files, stageAs: 'cells/*') )
    path(genes)
    path(drivers)
    path(amp_genes)
    path(centromeres)

  output:
    tuple( val(donor_id), path("${donor_id}.cnv_regions.tsv"), emit: regions)
    tuple( val(donor_id), path("${donor_id}.cnv_*"), emit: all)

  script:
    def driver_arg = drivers ? "--drivers ${drivers}" : ''
    def amp_arg = amp_genes ? "--amp-genes ${amp_genes}" : ''
    def args = task.ext.args ?: ''
    """
    MPLCONFIGDIR=\$PWD/.mpl ptato_cnv_batch.py --dir cells --out ${donor_id} \\
      --genes ${genes} ${driver_arg} ${amp_arg} --centromeres ${centromeres} ${args}
    """
  stub:
    """
    printf 'sample\\tchrom\\tstart\\tend\\tcopy_number\\tloh\\n' > ${donor_id}.cnv_regions.tsv
    touch ${donor_id}.cnv_regions.filtered.tsv ${donor_id}.cnv_qc.tsv ${donor_id}.cnv_focal.tsv
    touch ${donor_id}.cnv_overview.pdf ${donor_id}.cnv_karyograms.pdf
    """
}
