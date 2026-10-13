process shapeit {
  tag {"shapeit ${donor_id} ${chrom}"}
  label 'shapeit'
  label 'shapeit_4_2_2'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/biocontainers/' + params.containers.shapeit4 :
        'biocontainers/' + params.containers.shapeit4 }"
      
  input:
    tuple( val(donor_id), val(sample_id), path(vcf_gz), path(tbi), val(chrom) )
    path( references )
    path( map_files )

  output:
    tuple( val(donor_id), val(sample_id), val(chrom), path("${sample_id}.${chrom}.phased.vcf.gz"), emit: phased_vcf)

  script:
    def args = task.ext.args ?: ''
    """
    host=\$(hostname)
    echo \${host}
    
    shapeit4 \
    --input ${vcf_gz} \
    --region ${chrom} \
    --output ${sample_id}.${chrom}.phased.vcf.gz \
    --map chr${chrom}.b38.gmap.gz \
    --thread ${task.cpus} \
    --sequencing \
    --reference CCDG_14151_B01_GRM_WGS_2020-08-05_chr${chrom}.filtered.shapeit2-duohmm-phased.vcf.gz \
    ${args}
    """

  stub:
    """
    touch ${sample_id}.${chrom}.phased.vcf.gz
    """
}
