// One annotated VCF per batch (bin/ptato_donor_vcf.py, phase B3): every variant PTATO scored in any cell, one column
// per cell with the PTAprob used, PASS/FAIL and the Dioscuri fields DS / DSP / DSC / DSR; each cell's cutoff and
// Dioscuri purity in the header.
// Standard-library Python, run in the SMuRF image; bgzip + index at the end with its pysam (bin/bgzip_tabix.py).
process PTATO_DONOR_VCF {
  tag "${run_id}"
  label 'process_low'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.smurf :
        params.artifact_registry_path + '/' + params.containers.smurf }"

  input:
    tuple val(run_id), val(sample_ids), path(snv_scored), path(snv_pass), path(indel_scored), path(indel_pass), path(dioscuri), path(cutoffs)
  output:
    tuple val(run_id), path("${run_id}.ptato.donor.vcf.gz"), path("${run_id}.ptato.donor.vcf.gz.tbi"), emit: vcf
  script:
    // comma-separated, in the same cell order; [ x ].flatten() also covers a batch with one cell (not a list)
    def samples_csv = [ sample_ids ].flatten().join(',')
    def snv_scored_csv = [ snv_scored ].flatten().join(',')
    def snv_pass_csv = [ snv_pass ].flatten().join(',')
    def indel_scored_csv = [ indel_scored ].flatten().join(',')
    def indel_pass_csv = [ indel_pass ].flatten().join(',')
    def dioscuri_csv = [ dioscuri ].flatten().join(',')
    def cutoff_csv = [ cutoffs ].flatten().join(',')
    def args = task.ext.args ?: ''
    """
    ptato_donor_vcf.py --run ${run_id} --samples ${samples_csv} \\
        --snv-scored ${snv_scored_csv} --snv-pass ${snv_pass_csv} \\
        --indel-scored ${indel_scored_csv} --indel-pass ${indel_pass_csv} \\
        --dioscuri ${dioscuri_csv} --cutoff ${cutoff_csv} --out ${run_id}.ptato.donor.vcf ${args}
    bgzip_tabix.py ${run_id}.ptato.donor.vcf     # bgzip + index here (was a separate task)
    """
  stub:
    """
    printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n' > ${run_id}.ptato.donor.vcf
    touch ${run_id}.ptato.donor.vcf.gz ${run_id}.ptato.donor.vcf.gz.tbi
    """
}
