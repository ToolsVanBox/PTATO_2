// SMuRF v4 (pysam). Settings: the [SMuRF] section of thresholds.ini (params.thresholds_ini); the blacklist path comes
// from the resource config (--blacklist), so the thresholds file holds no paths. SMuRF writes the per-cell VCFs itself
// (--split_samples: exact sample names; no file for the normal) - replaces scripts/split_in_single_sample_vcfs.sh.
process smurf {
  tag {"SMuRF ${germline_sample_id}"}
  label 'SMuRF'

  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.smurf :
        params.artifact_registry_path + '/' + params.containers.smurf }"

  input:
    tuple( val(donor_id), val(germline_sample_id), path(germline_vcf), path( germline_tbi), val(bam_sample_ids), path(bam_files), path(bai_files), val(bulk_name) )
    path( thresholds )
    path( blacklist )
  output:
    tuple val(donor_id), path("${germline_sample_id}.SMuRF.vcf.gz"), path("${germline_sample_id}.SMuRF.vcf.gz.tbi"), emit: smurf_vcf
    tuple val(donor_id), path("${germline_sample_id}.SMuRF.filtered.vcf"), emit: smurf_filtered_vcf
    // per-cell VCFs bgzipped + indexed here (bin/bgzip_tabix.py; was a separate bgzip/tabix task per cell)
    tuple val(donor_id), path("${germline_sample_id}_*.SMuRF.filtered.vcf.gz"), path("${germline_sample_id}_*.SMuRF.filtered.vcf.gz.tbi"), emit: smurf_filtered_single_vcf

  script:
    def bam_args = bam_files.collect { f -> "-b $f" }.join(" ")
    // SMuRF names its outputs after the input file: run it on <germline_sample_id>.vcf.gz
    """
    if [ "${germline_vcf}" != "${germline_sample_id}.vcf.gz" ]; then
      ln -s ${germline_vcf} ${germline_sample_id}.vcf.gz
      ln -s ${germline_tbi} ${germline_sample_id}.vcf.gz.tbi
    fi

    python /smurf/SMuRF.py \\
      -i ${germline_sample_id}.vcf.gz \\
      ${bam_args} \\
      -n ${bulk_name} \\
      -t ${task.cpus} \\
      -c ${thresholds} \\
      --blacklist ${blacklist} \\
      --split_samples

    bgzip_tabix.py ${germline_sample_id}_*.SMuRF.filtered.vcf
    """
  stub:
    def cells = (bam_sample_ids instanceof List ? bam_sample_ids : [bam_sample_ids]).findAll { s -> s != bulk_name }
    def per_cell = cells.collect { s -> "touch ${germline_sample_id}_${s}.SMuRF.filtered.vcf.gz ${germline_sample_id}_${s}.SMuRF.filtered.vcf.gz.tbi" }.join("\n    ")
    """
    touch ${germline_sample_id}.SMuRF.vcf.gz ${germline_sample_id}.SMuRF.vcf.gz.tbi ${germline_sample_id}.SMuRF.filtered.vcf
    ${per_cell}
    """
}
