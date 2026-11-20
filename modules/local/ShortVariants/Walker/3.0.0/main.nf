// Walker 3.0.0 (linked-read evidence; read and mate-pair linkage, per-cell background discordance, QC report).
// Per cell, with only that cell's BAM. Optional inputs:
//   phased_vcfs / phased_tbis: SHAPEIT's per-chromosome phased VCFs (QC only: read-based vs statistical phase;
//                              params.walker_phased_qc); an empty list = not used
//   fasta / fai:               reference for the 96-channel profiles in the QC report
//   signatures:                reference 96-channel signatures for the QC report ([] = none)
//   normal_ids:                the normal sample(s) of the batch; with params.walker_ghet_from_normal the gHets are
//                              the sites het in the normal (not in the cell's own genotype), and the normal's phased
//                              genotypes join the read-backed haplotype blocks
// Walker settings come from thresholds.ini [Walker] (ext.args, configs/modules.config).
process walker {
  tag {"walker ${sample_id}"}
  label 'walker'
  label 'walker_3_0_0'
  label 'process_medium'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.walker :
        params.artifact_registry_path + '/' + params.containers.walker }"

  input:
    tuple( val(donor_id), val(germline_sample_id), path(germline_vcf), path(germline_tbi), val(bam_sample_ids), path(bam_files), path(bai_files), val(sample_id), path(somatic_vcf), path(somatic_tbi), path(phased_vcfs, stageAs: 'phased/*'), path(phased_tbis, stageAs: 'phased/*') )
    path(fasta)
    path(fai)
    val(normal_ids)
    path(signatures)

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.walker.vcf"), path("${sample_id}.walker.bed"), path("${sample_id}.walker.txt"), emit: walker_out)
    tuple( val(donor_id), val(sample_id), path("${sample_id}.walker.qc.pdf"), path("${sample_id}.walker.qc.tsv"), emit: qc)
    tuple( val(donor_id), val(sample_id), path("${sample_id}.walker.pairs.txt"), emit: pairs)
    tuple( val(donor_id), val(sample_id), path("${sample_id}.walker.burden.txt"), emit: burden, optional: true)

  script:
    def b = bam_files ? ' -b ' + [ bam_files ].flatten().join(' -b ') : ''
    def phased = [ phased_vcfs ].flatten().findAll { f -> f }.collect { f -> "--phased-vcf ${f}" }.join(' ')
    def args = task.ext.args ?: ''
    def normal = [ normal_ids ].flatten().findAll { n -> n }
    def ghet = params.walker_ghet_from_normal.toString().toBoolean() && normal ? "--ghet-sample ${normal[0]}" : ''
    def sigs = [ signatures ].flatten().findAll { f -> f }
    def sig = sigs ? "--signatures ${sigs[0]}" : ''
    """
    python /walker/walker.py \\
    -g ${germline_vcf} \\
    -s ${somatic_vcf} \\
    -t ${task.cpus} \\
    ${b} \\
    -o ${sample_id} \\
    ${ghet} \\
    --reference ${fasta} \\
    ${sig} \\
    ${phased} \\
    -f vcf -f bed -f txt -f pdf \\
    ${args}
    """
  stub:
    """
    touch ${sample_id}.walker.vcf ${sample_id}.walker.bed ${sample_id}.walker.txt ${sample_id}.walker.pairs.txt
    touch ${sample_id}.walker.qc.pdf ${sample_id}.walker.qc.tsv ${sample_id}.walker.burden.txt
    """
}
