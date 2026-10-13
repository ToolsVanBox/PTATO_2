process walker {
  tag {"walker ${sample_id}"}
  label 'walker'
  label 'walker_2_2_0'
  label 'process_medium'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.walker :
        params.artifact_registry_path + '/' + params.containers.walker }"

  input:
    tuple( val(donor_id), val(germline_sample_id), path(germline_vcf), path( germline_tbi), val(bam_sample_ids), path(bam_files), path(bai_files), val(sample_id), path(somatic_vcf), path(somatic_tbi) )

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.walker.vcf"), path("${sample_id}.walker.bed"), path("${sample_id}.walker.txt"), emit: walker_out)

  script:
    b = bam_files ? ' -b ' + bam_files.join(' -b ') : ''

    """
    host=\$(hostname)
    echo \${host}
    
    ls -lh ./

    python /walker/walker.py \
    -g ${germline_vcf} \
    -s ${somatic_vcf} \
    -t ${task.cpus} \
    ${b} \
    -o ${sample_id} \
    -f vcf -f bed -f txt

#    touch ${sample_id}.walker.vcf
#    touch ${sample_id}.walker.bed
#    touch ${sample_id}.walker.txt
    
    """

  stub:
    """
    touch ${sample_id}.walker.vcf ${sample_id}.walker.bed ${sample_id}.walker.txt
    """
}
