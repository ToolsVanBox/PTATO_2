process SnpSift {
  tag {"SnpSift ${donor_id}"}
  label 'SnpSift'
  label 'SnpSift_4_3_1t__1'
  label 'process_low'

  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.snpsift :
        'biocontainers/' + params.containers.snpsift }"

  input:
    tuple( val(donor_id), val(sample_id), path(vcf_gz), path(tbi), val(normal_sample_ids) )

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.germline.vcf"), emit: phased_vcf)

    script:
    normals = (normal_sample_ids instanceof List) ? normal_sample_ids.join(" ") : normal_sample_ids
    def args = task.ext.args ?: ''
    """
    isHET_ARRAY=()
    VAF_ARRAY=()
    # grep -m1 stops reading early, so zcat gets SIGPIPE (exit 141); with pipefail that would fail the task.
    # Read errors still surface in the full zcat below.
    HEADER=\$( (zcat ${vcf_gz} || true) | grep -m1 "^#CHROM" | cut -f 10-)
    if [ -z "\${HEADER}" ]; then
        echo "ERROR: no #CHROM header line found in ${vcf_gz}" >&2
        exit 1
    fi
    N=\$(echo \${HEADER} | grep -o " " | wc -l)

    for NORMAL in ${normals}; do
        # 0-based sample column of the normal, by exact match on the tab-separated sample names (a substring match
        # picked a cell whose name contains the normal's, e.g. D1C1 before D1)
        NORMAL_GEN_ID=\$(printf '%s\\n' "\${HEADER}" | awk -F'\\t' -v n="\${NORMAL}" '{ k = 0; for (i = 1; i <= NF; i++) if (\$i == n) { k++; c = i - 1 } } END { if (k == 1) print c; else print "ERR" k }')
        if [ "\${NORMAL_GEN_ID#ERR}" != "\${NORMAL_GEN_ID}" ]; then
            echo "ERROR: normal sample \${NORMAL} found \${NORMAL_GEN_ID#ERR} times among the VCF samples (need exactly 1)" >&2
            exit 1
        fi
        isHET="isHet(GEN[\${NORMAL_GEN_ID}])"
        VAF="(GEN[\${NORMAL_GEN_ID}].AD[1]/(GEN[\${NORMAL_GEN_ID}].AD[0]+0.001+GEN[\${NORMAL_GEN_ID}].AD[1]))>0.3"
        isHET_ARRAY+=("\${isHET}")
        VAF_ARRAY+=("\$VAF")
    done

    # Safely handle potentially empty arrays under 'set -u'
    if [ \${#isHET_ARRAY[@]} -eq 0 ]; then
        echo "ERROR: No normal sample IDs found in VCF header!" >&2
        exit 1
    fi
    
    isHET_STRING="\${isHET_ARRAY[*]}"
    isHet=\${isHET_STRING// / & }
    VAF_STRING="\${VAF_ARRAY[*]}"
    vaf=\${VAF_STRING// / & }

    # Germline hets (het in the normal): (a) known population SNPs - INFO/GNOMAD_COMMON from the gnomAD annotation step
    # (replaces the dbSNP rsID rule; ASAP writes no rsIDs, so that rule selected nothing) - or (b) normal VAF > 0.3 and
    # called in (almost) every sample. Without the marker (gnomad_annotation = false) only (b) applies.
    # (zcat || true): grep -q stops early, zcat gets SIGPIPE, which pipefail would turn into 'not found'
    if (zcat ${vcf_gz} || true) | grep -m1 -q '^##INFO=<ID=GNOMAD_COMMON,'; then
        KNOWN="( (exists GNOMAD_COMMON) & (GNOMAD_COMMON[0] = 1) & \${isHet} ) | "
    else
        KNOWN=""
    fi
    zcat ${vcf_gz} | \
    SnpSift filter \
    "\${KNOWN}( \${vaf} & \${isHet} & (countVariant() >= \${N}) ) \
    ${args} \
    " > ${sample_id}.germline.vcf
    """
  stub:
    """
    touch ${sample_id}.germline.vcf
    """
}
