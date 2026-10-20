// From ASAP (modules/local/gnomad/annotate/main.nf, ASAP v1.1.0), unchanged: same resource and same INFO/GNOMAD_COMMON
// definition on both sides (INTERFACE.md, shared thresholds). PTATO runs it on the VCF that goes into SMuRF, whose
// known_variant_info = GNOMAD_COMMON (thresholds.ini) then filters common alleles as KnownVariant.
process BCFTOOLS_ANNOTATE_GNOMAD {
    // Marks every ALT allele that is in the marker-only gnomAD resource (alleles with faf95_grpmax >= 0.001, see
    // prepare_gnomad_common_resource.sh) with INFO/GNOMAD_COMMON (Number=A, Integer): 1 for a matching allele, 0 for a
    // non-matching one on a record where another allele matches; the field is absent if no allele matches. Records, FILTER
    // and genotypes are not touched (checked: record count).
    // How: the VCF is reduced to its sites and split into biallelic rows; `bcftools isec -c none` keeps the rows with exactly the
    // same CHROM, POS, REF and ALT as a resource row; those are then put back per record into one exact key table
    // (CHROM, POS, REF, full ALT string -> vector) that `bcftools annotate` writes. (Annotating straight from the resource with
    // `bcftools annotate -a resource.vcf.gz` was tried first: with several records at one position on both sides it missed
    // alleles and reordered records.) Unsplit multi-allelic records need no splitting of the output.
    // Limit: alleles are compared as written. A multi-allelic record that holds an indel and a SNV at one position has
    // all its alleles padded to the longest REF (e.g. CAT>C,TAT), so the SNV allele is not the resource's C>T and is missed.
    // The number of such records is logged below.
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(vcf), path(tbi)
    tuple path(gnomad), path(gnomad_tbi)

    output:
    tuple val(meta), path("*.vcf.gz")    , emit: vcf
    tuple val(meta), path("*.vcf.gz.tbi"), emit: tbi
    path "versions.yml"                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    export LC_ALL=C
    # contig names of the VCF and of the resource must match (typically chr1 vs 1), or nothing would match, silently
    bcftools view -h $vcf | sed -n 's/^##contig=<ID=\\([^,>]*\\).*/\\1/p' | sort -u > vcf_contigs.txt
    bcftools view -h $gnomad | sed -n 's/^##contig=<ID=\\([^,>]*\\).*/\\1/p' | sort -u > gnomad_contigs.txt
    if [ "\$(comm -12 vcf_contigs.txt gnomad_contigs.txt | wc -l)" -eq 0 ]; then
        echo "ERROR: the gnomAD resource $gnomad shares no contig name with the VCF. VCF contigs e.g. \$(head -3 vcf_contigs.txt | tr '\\n' ' '); resource contigs e.g. \$(head -3 gnomad_contigs.txt | tr '\\n' ' ')" >&2
        exit 1
    fi

    # biallelic sites of the VCF that are in the resource, exactly (CHROM POS REF ALT)
    # (temporary files are BCF, not *.vcf.gz: the output and publish patterns of this process are *.vcf.gz)
    bcftools view -G -Ou $vcf | bcftools norm -m- -Ob -o split_sites.bcf
    bcftools index split_sites.bcf
    bcftools isec -c none -n=2 -w1 -Ob -o matched.bcf split_sites.bcf $gnomad
    bcftools view -H matched.bcf | cut -f1,2,4,5 > matched.tsv

    # (plain awk only: the bcftools 1.17 container's awk is busybox, which read 'v (cond ? a : b) m' as a function call v(...) and stopped with
    #  'Call to undefined function' on the first HPC Re-genotyping test; so no 'name (' concatenation and no parenthesised 'in' tests)
    # one key row per record with at least one matching allele: CHROM, POS, REF, ALT string, vector (1 = in the resource, 0 = not)
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' $vcf \\
        | awk -v mf=matched.tsv 'BEGIN{FS=OFS="\\t"; while ((getline l < mf) > 0) { split(l, f, "\\t"); hit[f[1] SUBSEP f[2] SUBSEP f[3] SUBSEP f[4]] = 1 } }
            { n = split(\$4, a, ","); v = ""; sep = ""; any = 0
              for (i = 1; i <= n; i++) { k = \$1 SUBSEP \$2 SUBSEP \$3 SUBSEP a[i]; m = 0; if (k in hit) m = 1; if (m) any = 1; v = v sep m; sep = "," }
              if (any) print \$1, \$2, \$3, \$4, v }' > gnomad_keys.tsv

    echo '##INFO=<ID=GNOMAD_COMMON,Number=A,Type=Integer,Description="1 = this exact allele (CHROM, POS, REF, ALT) is in the gnomAD v4.1.1 genomes resource of alleles with faf95_grpmax >= 0.001; 0 = another allele of the record is, this one is not. Absent: no allele of the record is in that resource (not common), NOT absent from gnomAD.">' > header_gnomad.txt
    if [ -s gnomad_keys.tsv ]; then
        bgzip -c gnomad_keys.tsv > gnomad_keys.tsv.gz
        tabix -s1 -b2 -e2 gnomad_keys.tsv.gz
        bcftools annotate -a gnomad_keys.tsv.gz -h header_gnomad.txt -c CHROM,POS,REF,ALT,INFO/GNOMAD_COMMON \\
            --threads ${task.cpus} -Oz -o ${prefix}.vcf.gz $vcf
    else
        echo "WARNING: no allele of any record is in the gnomAD resource" >&2
        bcftools annotate -h header_gnomad.txt --threads ${task.cpus} -Oz -o ${prefix}.vcf.gz $vcf
    fi
    # (no --write-index: the bcftools 1.17 container's annotate does not accept it, so the index is made separately)
    bcftools index -t ${prefix}.vcf.gz

    # count the records themselves: the input's index may carry no record counts (GATK's own tabix indexes do not), and then
    # "bcftools index -n" reports 0 ("0 in, 2095145 out" on the first HPC Discovery test)
    n_in=\$(bcftools view -H $vcf | wc -l | tr -d ' ')
    n_out=\$(bcftools view -H ${prefix}.vcf.gz | wc -l | tr -d ' ')
    if [ "\$n_in" != "\$n_out" ]; then
        echo "ERROR: record count changed by the annotation: \$n_in in, \$n_out out" >&2
        exit 1
    fi
    n_padded=\$(bcftools query -f '%REF\\t%ALT\\n' $vcf | awk 'BEGIN{FS="\\t"}{ n = split(\$2, a, ","); if (n > 1 && length(\$1) > 1) for (i = 1; i <= n; i++) if (length(a[i]) == length(\$1)) { c++; break } } END{print c + 0}')
    echo "annotated \$n_out records; \$(wc -l < gnomad_keys.tsv) with at least one GNOMAD_COMMON allele; \$n_padded multi-allelic records with an allele as long as a REF > 1 base (padded form, a SNV allele may be missed)"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: stub
    END_VERSIONS
    """
}
