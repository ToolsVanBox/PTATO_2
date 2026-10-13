process smurf {
  tag {"SMuRF ${germline_sample_id}"}
  label 'SMuRF'
  label 'SMuRF_3_0_2'
    
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.smurf :
        params.artifact_registry_path + '/' + params.containers.smurf }"
  
  input:
    tuple( val(donor_id), val(germline_sample_id), path(germline_vcf), path( germline_tbi), val(bam_sample_ids), path(bam_files), path(bai_files), val(bulk_name) )
    path( config )
  output:
    tuple val(donor_id), path("*SMuRF.vcf"), emit: smurf_vcf
    tuple val(donor_id), path("${germline_sample_id}.SMuRF.filtered.vcf"), emit: smurf_filtered_vcf
    tuple val(donor_id), path("${germline_sample_id}_*.SMuRF.filtered.vcf"), emit: smurf_filtered_single_vcf

  script:
    //b = bam_files ? ' -b ' + bam_files.join(' -b ') : ''
    //n = bulk_names ? ' -n ' + bulk_names.join(' -n ') : ''
    def bam_args = bam_files.collect { "-b $it" }.join(" ")
    """
    host=\$(hostname)
    echo \${host}

    ls -lh ./
    
    export projectDir=${projectDir}

    python /smurf/SMuRF.py \
    -i ${germline_vcf} \
    ${bam_args} \
    -n ${bulk_name} \
    -t ${task.cpus} \
    -c ${config}
    
    mv *.SMuRF.vcf ./${donor_id}.SMuRF.vcf
    mv *.SMuRF.filtered.vcf ./${donor_id}.SMuRF.filtered.vcf
    
    bash /smurf/scripts/split_in_single_sample_vcfs.sh ./${donor_id}.SMuRF.filtered.vcf
    
    if [[ "${bulk_name}" != "-n" ]]; then
      rm -f ${germline_sample_id}_${bulk_name}.SMuRF.filtered.vcf*
    fi

    touch ${germline_sample_id}.SMuRF.vafplot.pdf
    """

  stub:
    def cells = (bam_sample_ids instanceof List ? bam_sample_ids : [bam_sample_ids]).findAll { s -> s != bulk_name }
    def per_cell = cells.collect { s -> "touch ${germline_sample_id}_${s}.SMuRF.filtered.vcf" }.join("\n    ")
    """
    touch ${donor_id}.SMuRF.vcf ${germline_sample_id}.SMuRF.filtered.vcf
    ${per_cell}
    """
}
