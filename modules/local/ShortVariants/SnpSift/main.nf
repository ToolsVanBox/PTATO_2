process SnpSift {
  tag {"SnpSift ${donor_id}"}
  label 'SnpSift'
  label 'SnpSift_4_3_1t__1'
  label 'process_low'

  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/biocontainers/' + params.containers.snpsift :
        'biocontainers/' + params.containers.snpsift }"

  input:
    tuple( val(donor_id), val(sample_id), path(vcf_gz), path(tbi), val(normal_sample_ids) )

  output:
    tuple( val(donor_id), val(sample_id), path("${sample_id}.germline.vcf"), emit: phased_vcf)

    script:
    normals = (normal_sample_ids instanceof List) ? normal_sample_ids.join(" ") : normal_sample_ids
    def args = task.ext.args ?: ''
    """
    host=\$(hostname)
    echo \${host}

    isHET_ARRAY=()
    VAF_ARRAY=()
    HEADER=\$(zcat ${vcf_gz} | grep -m1 "^#CHROM" | cut -f 10-)
    N=\$(echo \${HEADER} | grep -o " " | wc -l)

    for NORMAL in ${normals}; do
        NORMAL_GEN_ID=\$(echo \${HEADER/\${NORMAL}//} | cut -d/ -f1 | wc -w | tr -d ' ')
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

    zcat ${vcf_gz} | \
    SnpSift filter \
    "( (exists ID) & (ID =~ 'rs') & \${isHet} ) | \
    ( \${vaf} & \${isHet} & (countVariant() >= \${N}) ) \
    ${args} \
    " > ${sample_id}.germline.vcf
    """

  stub:
    """
    touch ${sample_id}.germline.vcf
    """
}
