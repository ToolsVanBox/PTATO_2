process smurf {
  tag {"SMuRF ${germline_sample_id}"}
  label 'SMuRF'
  label 'SMuRF_3_0_2'
    
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/smurf:3.0.4':
        params.artifact_registry_path + '/smurf:3.0.5' }"
  
  input:
    tuple( val(donor_id), val(germline_sample_id), path(germline_vcf), path( germline_tbi), val(bam_sample_ids), path(bam_files), path(bai_files), val(bulk_names) )
    path( config )
  output:
    tuple val(donor_id), path("*SMuRF.vcf"), emit: smurf_vcf
    tuple val(donor_id), path("${germline_sample_id}.SMuRF.filtered.vcf"), emit: smurf_filtered_vcf
    tuple val(donor_id), path("${germline_sample_id}_*.SMuRF.filtered.vcf"), emit: smurf_filtered_single_vcf

  script:
    b = bam_files ? ' -b ' + bam_files.join(' -b ') : ''
    n = bulk_names ? ' -n ' + bulk_names.join(' -n ') : ''

    """
    host=\$(hostname)
    echo \${host}

    ls -lh ./
    
    export projectDir=${projectDir}

    python /smurf/SMuRF.py \
    -i ${germline_vcf} \
    ${b} \
    ${n} \
    -t ${task.cpus} \
    -c ${config}

    bash /smurf/scripts/split_in_single_sample_vcfs.sh ${germline_sample_id}.SMuRF.filtered.vcf
    
    for BULK in ${n}; do
      if [[ "\${BULK}" != "-n" ]]; then
        rm ${germline_sample_id}_\${BULK}.SMuRF.filtered.vcf*
      fi
    done
    
    touch ${germline_sample_id}.SMuRF.vafplot.pdf
    """
}
