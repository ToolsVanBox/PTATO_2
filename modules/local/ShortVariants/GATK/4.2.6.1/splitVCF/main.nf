process SplitVcfs {
  tag {"GATK SplitVcfs ${sample_id}"}
  label 'GATK_4_2_6_1'
  label 'GATK_4_2_6_1_SplitVcfs'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        ( params.gatk4_sif ?: 'docker://community.wave.seqera.io/library/' + params.containers.gatk4 ) :
        params.artifact_registry_path + '/' + params.containers.gatk4 }"
      
  input:
    tuple( val(donor_id), val(sample_id), path(vcf), path(tbi) )

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.snvs.vcf.gz"), path("${sample_id}.snvs.vcf.gz.tbi"), path("${sample_id}.indels.vcf.gz"), path("${sample_id}.indels.vcf.gz.tbi"), emit: split_vcfs )

  script:
    def args = task.ext.args ?: ''
    """
    gatk --java-options "-Xmx${task.memory.toGiga()-4}g -Djava.io.tmpdir=\$TMPDIR" \
    SplitVcfs \
    -I ${vcf} \
    -SNP_OUTPUT ${sample_id}.snvs.vcf.gz \
    -INDEL_OUTPUT ${sample_id}.indels.vcf.gz \
    -STRICT false \
    ${args}
    """
  stub:
    """
    touch ${sample_id}.snvs.vcf.gz ${sample_id}.snvs.vcf.gz.tbi ${sample_id}.indels.vcf.gz ${sample_id}.indels.vcf.gz.tbi
    """
}
