// ResolveOME artefact pre-filter (port of BCN_Nadeu_CustomPTAFiltering, Nadeu lab; see PTATO_2.0.0_PLAN.md).
// Removes artefact SNVs from the input VCF before PTATO, using a pile-up of every VCF position in every BAM.
// Thresholds: [ResolveOME] in thresholds.ini. Germline sites are filtered as well, as in the original tool.

// Every position of the VCF (as `bcftools view -H | cut -f 1,2` in the original)
process RESOLVEOME_POSITIONS {
  tag "${meta.id}"
  label 'process_low'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

  input:
    tuple val(meta), path(vcf), path(tbi)
  output:
    tuple val(meta), path("${meta.id}.positions.txt"), emit: positions
  script:
    """
    bcftools view -H ${vcf} | cut -f 1,2 > ${meta.id}.positions.txt
    """
  stub:
    """
    printf '1\\t100\\n' > ${meta.id}.positions.txt
    """
}

// The original's two pile-ups per BAM: SD of read starts WITHOUT overlap removal, VAF WITH it (samtools default)
process RESOLVEOME_PILEUP {
  tag "${meta.id}"
  label 'process_low'
  label 'process_long'          // reads the whole BAM
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.samtools :
        'biocontainers/' + params.containers.samtools }"

  input:
    tuple val(meta), path(bam), path(bai), path(positions)
    tuple path(fasta), path(fai)
    val(base_quality)
    val(mapping_quality)
  output:
    tuple val(meta), path("${meta.id}.pileup_1_bpstart.txt.gz"), path("${meta.id}.pileup_1_vaf.txt.gz"), emit: pileups
  script:
    def opts = "-f ${fasta} --no-output-ends --no-output-del --no-output-del --no-output-ins --no-output-ins --output-BP-5 -A -Q ${base_quality} -q ${mapping_quality} -l ${positions}"
    """
    samtools mpileup ${bam} ${opts} --disable-overlap-removal | gzip -1 > ${meta.id}.pileup_1_bpstart.txt.gz
    samtools mpileup ${bam} ${opts} | gzip -1 > ${meta.id}.pileup_1_vaf.txt.gz
    """
  stub:
    """
    echo | gzip > ${meta.id}.pileup_1_bpstart.txt.gz
    echo | gzip > ${meta.id}.pileup_1_vaf.txt.gz
    """
}

// The original's 5_2_CustomFilter_convertPileup.py (-r variants), unchanged; standard-library Python only
process RESOLVEOME_CONVERT {
  tag "${meta.id}"
  label 'process_low'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.smurf :
        params.artifact_registry_path + '/' + params.containers.smurf }"

  input:
    tuple val(meta), path(bpstart_gz), path(vaf_gz)
  output:
    tuple val(meta), path("${meta.id}.pileup_2_bpstart.txt"), path("${meta.id}.pileup_2_vaf.txt"), emit: tables
  script:
    """
    gzip -dc ${bpstart_gz} > bpstart.txt
    gzip -dc ${vaf_gz} > vaf.txt
    resolveome_convert_pileup.py -i bpstart.txt -o ${meta.id}.pileup_2_bpstart.txt -r variants
    resolveome_convert_pileup.py -i vaf.txt -o ${meta.id}.pileup_2_vaf.txt -r variants
    rm bpstart.txt vaf.txt
    """
  stub:
    def h = 'Chrom\\tPosition\\tRef\\tAlt\\tDepth\\tAlt_depth\\tVAF\\tNum_reads_F\\tNum_reads_R\\tForw_SD\\tRev_SD'
    """
    printf '${h}\\n' > ${meta.id}.pileup_2_bpstart.txt
    printf '${h}\\n' > ${meta.id}.pileup_2_vaf.txt
    """
}

// The original's 5_3_CustomFilter_filter.R filter (base R port) over all samples of the batch
process RESOLVEOME_FILTER {
  tag "${run_id}"
  label 'process_high_memory'   // all samples' tables in memory (the original job asked for 50 GB)
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

  input:
    tuple val(run_id), val(sample_ids), path(bpstart_tables), path(vaf_tables)
    path(rna_editing)
    val(thr)       // [ median_vaf_min, median_vaf_inclusive, sd_bpstart_min, min_alt_reads_strand ]
  output:
    tuple val(run_id), path("${run_id}.resolveome.removed_sites.tsv"), emit: removed
    tuple val(run_id), path("${run_id}.resolveome.all_variants.tsv"), path("${run_id}.resolveome.PASS_variants.tsv"), emit: tables
  script:
    """
    resolveome_filter.R ${sample_ids.join(',')} ${thr[0]} ${thr[1]} ${thr[2]} ${thr[3]} ${rna_editing} ${run_id}.resolveome
    """
  stub:
    """
    printf 'Chrom\\tPosition\\tRef\\tAlt\\n' > ${run_id}.resolveome.removed_sites.tsv
    touch ${run_id}.resolveome.all_variants.tsv ${run_id}.resolveome.PASS_variants.tsv
    """
}

// Remove the sites from the VCF (bcftools isec -C -w1, as the original). The removed-sites VCF gets the input's
// contig lines and is sorted in the input's contig order (the original sorted 1..22,X,Y and wrote other contigs,
// e.g. decoys, as 'NA', which then matched nothing).
process RESOLVEOME_APPLY {
  tag "${meta.id}"
  label 'process_low'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

  input:
    tuple val(meta), path(vcf), path(tbi), path(removed_tsv)
  output:
    tuple val(meta), path("${meta.id}.resolveome.vcf.gz"), path("${meta.id}.resolveome.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.id}.resolveome.removed_sites.vcf.gz"), path("${meta.id}.resolveome.removed_sites.vcf.gz.tbi"), emit: removed_vcf
  script:
    """
    {
      echo '##fileformat=VCFv4.2'
      bcftools view -h ${vcf} | grep '^##contig=' || true
      printf '#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n'
      tail -n +2 ${removed_tsv} | awk 'BEGIN{FS=OFS="\\t"} {print \$1, \$2, ".", \$3, \$4, ".", ".", "."}'
    } > removed_unsorted.vcf
    bcftools sort -Oz -o ${meta.id}.resolveome.removed_sites.vcf.gz removed_unsorted.vcf
    bcftools index -t ${meta.id}.resolveome.removed_sites.vcf.gz
    bcftools isec -C -w1 ${vcf} ${meta.id}.resolveome.removed_sites.vcf.gz -Oz -o ${meta.id}.resolveome.vcf.gz
    bcftools index -t ${meta.id}.resolveome.vcf.gz
    rm removed_unsorted.vcf

    n_in=\$(bcftools view -H ${vcf} | wc -l | tr -d ' ')
    n_out=\$(bcftools view -H ${meta.id}.resolveome.vcf.gz | wc -l | tr -d ' ')
    n_rm=\$(bcftools view -H ${meta.id}.resolveome.removed_sites.vcf.gz | wc -l | tr -d ' ')
    echo "ResolveOME filter: \$n_in records in, \$n_out out, \$n_rm sites on the removal list"
    """
  stub:
    """
    echo | gzip > ${meta.id}.resolveome.vcf.gz
    touch ${meta.id}.resolveome.vcf.gz.tbi
    echo | gzip > ${meta.id}.resolveome.removed_sites.vcf.gz
    touch ${meta.id}.resolveome.removed_sites.vcf.gz.tbi
    """
}
