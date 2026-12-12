// Dioscuri 1.1.2 (linked-read evidence: read and mate-pair linkage to germline hets, noise mixture per cell, learned
// per-cell artefact model with purity, classes DSC at a per-cell expected FDR, context priors for C>T, QC report). Replaces Walker 3.0.0
// (decided 2026-12-02). Per cell, with only that cell's BAM. Optional inputs:
//   phased_vcfs / phased_tbis: SHAPEIT's per-chromosome phased VCFs (join read-backed haplotype blocks; phase QC page;
//                              params.dioscuri_phased_qc); an empty list = not used
//   fasta / fai:               reference for the 96-channel profiles in the QC report
//   signatures:                reference 96-channel signatures for the QC report ([] = none; then the signature check
//                              (thresholds.ini [Signatures] + params.signature_set, [Dioscuri] signature_floor) is left out)
//   cnv_table:                 copy-number / LOH regions per cell (params.dioscuri_cnv_table; [] = none): candidates in
//                              these regions are left out of the artefact-model fit and get FORMAT/DSR
//   normal_ids:                the normal sample(s) of the batch; with params.dioscuri_ghet_from_normal the gHets are
//                              the sites het in the normal (not in the cell's own genotype)
// Dioscuri settings come from thresholds.ini [Dioscuri] (ext.args; the signature check in ext.args2), configs/modules.config.
process dioscuri {
  tag {"dioscuri ${sample_id}"}
  label 'dioscuri'
  label 'dioscuri_1_1_2'
  label 'process_medium'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.dioscuri :
        params.artifact_registry_path + '/' + params.containers.dioscuri }"

  input:
    tuple( val(donor_id), val(germline_sample_id), path(germline_vcf), path(germline_tbi), val(bam_sample_ids), path(bam_files), path(bai_files), val(sample_id), path(somatic_vcf), path(somatic_tbi), path(phased_vcfs, stageAs: 'phased/*'), path(phased_tbis, stageAs: 'phased/*') )
    path(fasta)
    path(fai)
    val(normal_ids)
    path(signatures)
    path(cnv_table, stageAs: 'cnv/*')

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.dioscuri.vcf.gz"), path("${sample_id}.dioscuri.vcf.gz.tbi"), path("${sample_id}.dioscuri.bed"), path("${sample_id}.dioscuri.txt"), emit: dioscuri_out)
    tuple( val(donor_id), val(sample_id), path("${sample_id}.dioscuri.qc.pdf"), path("${sample_id}.dioscuri.qc.tsv"), emit: qc)
    tuple( val(donor_id), val(sample_id), path("${sample_id}.dioscuri.pairs.txt"), emit: pairs)
    tuple( val(donor_id), val(sample_id), path("${sample_id}.dioscuri.burden.txt"), emit: burden, optional: true)

  script:
    def b = bam_files ? ' -b ' + [ bam_files ].flatten().join(' -b ') : ''
    def phased = [ phased_vcfs ].flatten().findAll { f -> f }.collect { f -> "--phased-vcf ${f}" }.join(' ')
    def args = task.ext.args ?: ''
    def normal = [ normal_ids ].flatten().findAll { n -> n }
    def ghet = params.dioscuri_ghet_from_normal.toString().toBoolean() && normal ? "--ghet-sample ${normal[0]}" : ''
    def sigs = [ signatures ].flatten().findAll { f -> f }
    // the signature check needs the signatures file (Dioscuri stops otherwise)
    def sig = sigs ? "--signatures ${sigs[0]} ${task.ext.args2 ?: ''}" : ''
    def cnvs = [ cnv_table ].flatten().findAll { f -> f }
    def cnv = cnvs ? "--cnv-table ${cnvs[0]}" : ''
    """
    python /dioscuri/dioscuri.py \\
    -g ${germline_vcf} \\
    -s ${somatic_vcf} \\
    -t ${task.cpus} \\
    ${b} \\
    -o ${sample_id} \\
    ${ghet} \\
    --reference ${fasta} \\
    ${sig} \\
    ${cnv} \\
    ${phased} \\
    -f vcf -f bed -f txt -f pdf \\
    ${args}

    bgzip_tabix.py ${sample_id}.dioscuri.vcf     # bgzip + index here (was a separate task)
    """
  stub:
    """
    touch ${sample_id}.dioscuri.vcf.gz ${sample_id}.dioscuri.vcf.gz.tbi ${sample_id}.dioscuri.bed ${sample_id}.dioscuri.txt ${sample_id}.dioscuri.pairs.txt
    touch ${sample_id}.dioscuri.qc.pdf ${sample_id}.dioscuri.qc.tsv ${sample_id}.dioscuri.burden.txt
    """
}
