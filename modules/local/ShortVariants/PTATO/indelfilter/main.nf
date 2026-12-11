// Indel PTATO filter, ported from PTATO v1 (NextflowModules/Utils/ptatoFilter.nf, ptatoIndelFilter): keeps the indels
// with PTAprob <= 0.5 from excludeIndels (PTAprob 1 = on the indel exclude list or a C/T insertion of 5+ bases); since
// 2026-12-02 Dioscuri decides the indels it scores (contradicted: not PASS; supported cannot override PTAprob 1).
process ptatoIndelFilter {
  tag {"ptatoIndelFilter ${sample_id}"}
  label 'ptatoIndelFilter'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

  input:
    tuple( val(donor_id), val(sample_id), path(vcf), path(tbi), path(dioscuri_vcf), path(dioscuri_tbi) )

  output:
    // bgzipped + indexed here (bin/bgzip_tabix.R; was a separate task each)
    tuple( val(donor_id), val(sample_id), path("${sample_id}.indels.ptato.filtered.vcf.gz"), path("${sample_id}.indels.ptato.filtered.vcf.gz.tbi"), emit: ptatofilter_out)
    tuple( val(donor_id), val(sample_id), path("${sample_id}.indels.ptato.annotated.vcf.gz"), path("${sample_id}.indels.ptato.annotated.vcf.gz.tbi"), emit: annotated)

  script:
    // ext.args: thresholds.ini [PTATO] dioscuri_override, dioscuri_purity_warn, known_variant_info, fail_info_flags
    def args = task.ext.args ?: ''
    """
    ptatoIndelFilter.R ${vcf} ${dioscuri_vcf} ${sample_id}.indels.ptato.filtered.vcf ${args} ${sample_id}.indels.ptato.annotated.vcf
    bgzip_tabix.R ${sample_id}.indels.ptato.filtered.vcf ${sample_id}.indels.ptato.annotated.vcf
    """

  stub:
    """
    for f in ${sample_id}.indels.ptato.filtered.vcf ${sample_id}.indels.ptato.annotated.vcf; do touch \$f.gz \$f.gz.tbi; done
    """
}
