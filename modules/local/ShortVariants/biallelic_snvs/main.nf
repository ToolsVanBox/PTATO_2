// Biallelic SNVs of the input VCF, for the germline path (SnpSift -> SHAPEIT -> AB tables / Walker). Phase B3:
// SnpSift's het/VAF test reads AD[1] only (the first ALT allele), so multi-allelic records were judged on one allele;
// indels and multi-allelic records do not belong in the phasing / allelic-balance SNP set anyway.
process GERMLINE_BIALLELIC_SNVS {
  tag "${meta.id}"
  label 'process_low'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

  input:
    tuple val(meta), path(vcf), path(tbi)
  output:
    tuple val(meta), path("${meta.id}.biallelic_snvs.vcf.gz"), path("${meta.id}.biallelic_snvs.vcf.gz.tbi"), emit: vcf
  script:
    """
    bcftools view -m2 -M2 -v snps -Oz -o ${meta.id}.biallelic_snvs.vcf.gz ${vcf}
    bcftools index -t ${meta.id}.biallelic_snvs.vcf.gz
    """
  stub:
    """
    echo | gzip > ${meta.id}.biallelic_snvs.vcf.gz
    touch ${meta.id}.biallelic_snvs.vcf.gz.tbi
    """
}
