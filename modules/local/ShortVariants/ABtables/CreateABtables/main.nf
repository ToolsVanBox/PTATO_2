// Allelic-balance table of one cell, all chromosomes in ONE task (2026-12-11; was createABtable per cell and
// chromosome - 22 tasks per cell - and mergeABtable per cell). ABscript.R runs per chromosome as before, task.cpus at
// a time; the per-chromosome tables are then joined in file-name order with one header, exactly as mergeABtable did.
// On Google Batch every task waited ~2 min for its VM: 10 cells x 22 chromosomes were 220 VM starts.
// A chromosome that fails fails the task with its exit status (137, an out-of-memory kill, raises the memory).
process createABtable {
  tag {"createABtable ${sample_id}"}
  label 'createABtable'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

  input:
    // chroms[i] is the chromosome of phased_vcfs[i] (SHAPEIT's per-chromosome VCFs of the donor)
    tuple( val(donor_id), val(sample_id), val(chroms), path(phased_vcfs, stageAs: 'phased/*'), path(phased_tbis, stageAs: 'phased/*'), path(germline_vcf), path(germline_tbi), path(somatic_vcf), path(somatic_tbi) )
    val(normal_ids)

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.abtable.txt"), emit: ab_table)

  script:
    // params.ab_phase_source: 'cell' (each cell's own phased genotypes, as random forest v1.0.0 was trained) or 'normal'
    def normal = [ normal_ids ].flatten().findAll { n -> n }
    if ( params.ab_phase_source == 'normal' && !normal ) { error "ab_phase_source = 'normal' needs a normal sample" }
    def phase = params.ab_phase_source == 'normal' ? normal[0] : ''
    def vcfs = [ phased_vcfs ].flatten()
    def cs = [ chroms ].flatten()
    if ( vcfs.size() != cs.size() ) { error "createABtable ${sample_id}: ${cs.size()} chromosomes but ${vcfs.size()} phased VCFs" }
    def jobs = (0..<cs.size()).collect { i ->
        "ABscript.R ${somatic_vcf} ${germline_vcf} phased/${vcfs[i].name} ${cs[i]} ${sample_id}_${cs[i]}.abtable.txt ${params.ref_genome} ${phase}" }
    // merge order of the old mergeABtable: the per-chromosome tables sorted by file name
    def tables = cs.collect { c -> "${sample_id}_${c}.abtable.txt".toString() }.toSorted()
    """
    cat > jobs.txt <<'END_JOBS'
${jobs.join('\n')}
END_JOBS

    # at most ${task.cpus} chromosomes at a time; every exit status is collected (137 wins: memory)
    rc=0
    pids=()
    finish_oldest() {
      local s=0
      wait "\${pids[0]}" || s=\$?
      pids=( "\${pids[@]:1}" )
      if [ \$s -ne 0 ] && { [ \$rc -eq 0 ] || [ \$s -eq 137 ]; }; then rc=\$s; fi
    }
    while IFS= read -r job; do
      [ \${#pids[@]} -ge ${task.cpus} ] && finish_oldest
      bash -c "\$job" &
      pids+=( \$! )
    done < jobs.txt
    while [ \${#pids[@]} -gt 0 ]; do finish_oldest; done
    if [ \$rc -ne 0 ]; then echo "createABtable: a chromosome failed (exit \$rc)" >&2; exit \$rc; fi

    header=true
    for ab_table in ${tables.join(' ')}; do
      if \$header; then
        cat \$ab_table > ${sample_id}.abtable.txt
      else
        cat \$ab_table | tail -n+2 >> ${sample_id}.abtable.txt
      fi
      header=false
    done
    """
  stub:
    """
    touch ${sample_id}.abtable.txt
    """
}
