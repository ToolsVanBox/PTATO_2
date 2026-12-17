// SHAPEIT5 phase_common (based on nf-core modules/nf-core/shapeit5/phasecommon, same Wave image) - one chromosome.
// Reproducible by design: phase_common shares one random-number generator across threads, so only a single-threaded
// run with a fixed --seed gives identical output (SHAPEIT5 warns "Using multi-threading prevents reproducing a run by
// specifying --seed"). params.shapeit_threads therefore defaults to 1; chromosomes still run in parallel as tasks.
// Only this chromosome's genetic map and reference panel (+ index) are staged. Input sites absent from the reference
// panel are not phased (removed from the output; see the log). phase_common 5.1.1 writes BCF (it refuses a .vcf.gz
// name); SHAPEIT5_VCF below turns it into the bgzipped VCF the later steps read (its image has no bcftools).
process shapeit5 {
  tag {"shapeit5 ${donor_id} ${chrom}"}
  label 'shapeit'
  label 'shapeit_5_1_1'
  container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        ( params.shapeit5_sif ?: 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/fa/fa06870e893f9045944461e5b674adffec6deec41e8496b63ec54d44a98d6134/data' ) :
        params.artifact_registry_path + '/' + params.containers.shapeit5 }"

  input:
    tuple( val(donor_id), val(sample_id), path(vcf_gz), path(tbi), val(chrom), path(reference), path(reference_index), path(gmap) )

  output:
    tuple( val(donor_id), val(sample_id), val(chrom), path("${sample_id}.${chrom}.phased.bcf"), emit: phased_bcf)
    tuple( val(donor_id), val(chrom), path("${sample_id}.${chrom}.shapeit5.log"), emit: log)

  script:
    def args = task.ext.args ?: ''
    def threads = params.shapeit_threads as int
    """
    SHAPEIT5_phase_common \\
        --input ${vcf_gz} \\
        --region ${chrom} \\
        --reference ${reference} \\
        --map ${gmap} \\
        --thread ${threads} \\
        --seed ${params.shapeit_seed} \\
        --output ${sample_id}.${chrom}.phased.bcf \\
        --log ${sample_id}.${chrom}.shapeit5.log \\
        ${args}
    """
  stub:
    """
    touch ${sample_id}.${chrom}.phased.bcf ${sample_id}.${chrom}.shapeit5.log
    """
}

// BCF -> bgzipped VCF (same records and genotypes) + its tabix index
process SHAPEIT5_VCF {
  tag {"SHAPEIT5_VCF ${sample_id} ${chrom}"}
  label 'process_low'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

  input:
    tuple( val(donor_id), val(sample_id), val(chrom), path(bcf) )

  output:
    tuple( val(donor_id), val(sample_id), val(chrom), path("${sample_id}.${chrom}.phased.vcf.gz"), path("${sample_id}.${chrom}.phased.vcf.gz.tbi"), emit: phased_vcf)

  script:
    """
    bcftools view --no-version -Oz -o ${sample_id}.${chrom}.phased.vcf.gz ${bcf}
    bcftools index --tbi ${sample_id}.${chrom}.phased.vcf.gz     # the index here (was a separate tabix task per chromosome)
    """
  stub:
    """
    touch ${sample_id}.${chrom}.phased.vcf.gz ${sample_id}.${chrom}.phased.vcf.gz.tbi
    """
}
