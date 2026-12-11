// Genomic features of every SNV of one cell, in ONE task (2026-12-11; was 6 processes and 2 + 3 x features tasks per
// cell: sort, closest, groupby1, intersect, groupby2, intersectAll, groupbyAll). Same commands and arguments, run one
// after another in the bedtools image, so the output is unchanged; on Google Batch every task waited ~2 min for its VM.
//   <sample>.sorted.bed            the context BED sorted (excludeIndels reads it; intermediate/context/)
//   <sample>.features.groupby.bed  one row per SNV with its features (createSnvRfTable reads it; intermediate/features/)
// Per feature (params.features.closest / .intersect: [ name, BED, groupby columns ]): closest -d or intersect -wa -loj
// against the sorted context BED, then groupby -g 1,2,3; then all of them with intersect -wa -loj -f 1.0 -r -names and
// groupby (the intersect features first, then the closest ones, each sorted by file name, as before).
process contextFeatures {
  tag {"contextFeatures ${sample_id}"}
  label 'contextFeatures'
  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/biocontainers/' + params.containers.bedtools :
        'biocontainers/' + params.containers.bedtools }"

  input:
    tuple( val(donor_id), val(sample_id), path(bed) )
    path( feature_beds, stageAs: 'features/*' )    // every feature BED once (one file can serve two features)
    val( closest_features )                        // [ [ name, BED file name, groupby columns ], ... ]
    val( intersect_features )

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.sorted.bed"), emit: sorted_bed )
    tuple( val(donor_id), val(sample_id), path("${sample_id}.features.groupby.bed"), emit: features )

  script:
    def sorted = "${sample_id}.sorted.bed"
    def per_feature = { f, cmd -> """
    bedtools ${cmd} -a ${sorted} -b features/${f[1]} ${cmd == 'closest' ? '-d' : '-wa -loj'} > ${sample_id}.${f[0]}.bed
    bedtools groupby -i ${sample_id}.${f[0]}.bed ${f[2]} -g 1,2,3 > ${sample_id}.${f[0]}.groupby.bed""" }
    def closest_cmds = closest_features.collect { f -> per_feature.call(f, 'closest') }.join('')
    def intersect_cmds = intersect_features.collect { f -> per_feature.call(f, 'intersect') }.join('')
    // -b order of the old intersectAll step: intersect features, then closest features, each sorted by file name
    def by_name = { fs -> fs.collect { f -> "${sample_id}.${f[0]}.groupby.bed".toString() }.toSorted() }
    def b_files = by_name.call(intersect_features) + by_name.call(closest_features)
    """
    bedtools sort -i ${bed} > ${sorted}
    ${closest_cmds}
    ${intersect_cmds}

    names=''
    regex=".+\\.([A-Z]+).groupby.bed"
    for feature in ${b_files.join(' ')}; do
      if [[ \$feature =~ \$regex ]]; then
        name="\${BASH_REMATCH[1]}"
        names=\$names' '\$name
      fi
    done

    bedtools intersect -a ${sorted} ${b_files.collect { f -> "-b ${f}" }.join(' ')} -names \${names} -wa -loj -f 1.0 -r \\
      > ${sample_id}.features.bed
    bedtools groupby -i ${sample_id}.features.bed -g 1,2,3 -c 4,5,6,7,14 -o distinct,distinct,distinct,collapse,collapse -delim ";" \\
      > ${sample_id}.features.groupby.bed
    """
  stub:
    """
    touch ${sample_id}.sorted.bed ${sample_id}.features.groupby.bed
    """
}
