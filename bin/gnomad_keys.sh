#!/usr/bin/env bash
# gnomAD key table of the batch VCF (the key-building part of modules/local/gnomad/annotate, ASAP v1.1.0, same code):
#
#   gnomad_keys.sh <in.vcf.gz> <gnomad_common.vcf.gz>
#
# Writes in the current directory: gnomad_keys.tsv (CHROM POS REF ALT-string vector; empty if no allele matches),
# header_gnomad.txt (the INFO/GNOMAD_COMMON header line), n_records.txt (records of the input), n_padded.txt.
# bcftools annotate -a gnomad_keys.tsv.gz -c CHROM,POS,REF,ALT,INFO/GNOMAD_COMMON then writes the marker
# (bin/annotate_batch_vcf.sh). Definition of the marker: see the ASAP module; keep both equal.
set -euo pipefail
export LC_ALL=C
vcf=$1      # the batch VCF, or its sites-only copy (annotate_batch_vcf.sh): only CHROM POS REF ALT and the header are used
gnomad=$2
stamp() { echo "[$(date '+%H:%M:%S')]   gnomad keys: $*" >&2; }

# contig names of the VCF and of the resource must match (typically chr1 vs 1), or nothing would match, silently
bcftools view -h "$vcf" | sed -n 's/^##contig=<ID=\([^,>]*\).*/\1/p' | sort -u > vcf_contigs.txt
bcftools view -h "$gnomad" | sed -n 's/^##contig=<ID=\([^,>]*\).*/\1/p' | sort -u > gnomad_contigs.txt
if [ "$(comm -12 vcf_contigs.txt gnomad_contigs.txt | wc -l)" -eq 0 ]; then
    echo "ERROR: the gnomAD resource $gnomad shares no contig name with the VCF. VCF contigs e.g. $(head -3 vcf_contigs.txt | tr '\n' ' '); resource contigs e.g. $(head -3 gnomad_contigs.txt | tr '\n' ' ')" >&2
    exit 1
fi

stamp "split sites"
# biallelic sites of the VCF that are in the resource, exactly (CHROM POS REF ALT)
bcftools view -G -Ou "$vcf" | bcftools norm -m- -Ob -o split_sites.bcf
bcftools index split_sites.bcf
stamp "match with the resource"
bcftools isec -c none -n=2 -w1 -Ob -o matched.bcf split_sites.bcf "$gnomad"
bcftools view -H matched.bcf | cut -f1,2,4,5 > matched.tsv

stamp "key rows"
# one key row per record with at least one matching allele: CHROM, POS, REF, ALT string, vector (1 = in the resource, 0 = not)
# (plain awk only: the bcftools 1.17 container's awk is busybox: no 'name (' concatenation, no parenthesised 'in' tests).
#  The same pass counts the records and the padded multi-allelic records.)
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$vcf" \
    | awk -v mf=matched.tsv 'BEGIN{FS=OFS="\t"; while ((getline l < mf) > 0) { split(l, f, "\t"); hit[f[1] SUBSEP f[2] SUBSEP f[3] SUBSEP f[4]] = 1 } }
        { nrec++
          n = split($4, a, ","); v = ""; sep = ""; any = 0; pad = 0
          for (i = 1; i <= n; i++) { k = $1 SUBSEP $2 SUBSEP $3 SUBSEP a[i]; m = 0; if (k in hit) m = 1; if (m) any = 1; v = v sep m; sep = ","
                                     if (n > 1 && length($3) > 1 && length(a[i]) == length($3)) pad = 1 }
          if (pad) npad++
          if (any) print $1, $2, $3, $4, v > "gnomad_keys.tsv" }
        END { print nrec + 0 > "n_records.txt"; print npad + 0 > "n_padded.txt"; close("gnomad_keys.tsv") }'
[ -f gnomad_keys.tsv ] || : > gnomad_keys.tsv

echo '##INFO=<ID=GNOMAD_COMMON,Number=A,Type=Integer,Description="1 = this exact allele (CHROM, POS, REF, ALT) is in the gnomAD v4.1.1 genomes resource of alleles with faf95_grpmax >= 0.001; 0 = another allele of the record is, this one is not. Absent: no allele of the record is in that resource (not common), NOT absent from gnomAD.">' > header_gnomad.txt
echo "gnomAD keys: $(cat n_records.txt) records; $(wc -l < gnomad_keys.tsv | tr -d ' ') with at least one GNOMAD_COMMON allele; $(cat n_padded.txt) multi-allelic records with an allele as long as a REF > 1 base (padded form, a SNV allele may be missed)"
stamp "done"
