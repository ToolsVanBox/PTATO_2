#!/usr/bin/env python3
"""
docs/PTATO_SNV_VCF_fields.pdf: the flags and fields of the complete annotated SNV VCF (<cell>.snvs.ptato.vcf.gz).

    python3 docs/make_vcf_fields_pdf.py        (needs matplotlib)

Update the tables when an output changes. The script stops if bin/functions/annotate.R or bin/ptato_clonal_rescue.py
define an INFO field that is not listed here.
"""
import os
import re
import sys
import textwrap

DOCS = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(DOCS)
os.environ.setdefault('MPLCONFIGDIR', os.path.join(os.environ.get('TMPDIR', '/tmp'), 'ptato_mpl'))

import matplotlib                                      # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt                        # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages   # noqa: E402

UPDATED = '2026-12-10'
TITLE = 'PTATO 2 - complete SNV VCF: fields and flags'
OUT = os.path.join(DOCS, 'PTATO_SNV_VCF_fields.pdf')
FW = (0.21, 0.32, 0.29, 0.1)        # column widths: field, what, how to read, missing when
FH = ('Field (type)', 'What it is', 'How to read it', 'Missing when')

DECISION = [
    ('PTATO_STATUS (String)', 'The decision for this call in this cell.',
     'PASS; or the reason: PTAprob_above_cutoff, Dioscuri_contradicted, Known_variant, Fail_flag (the last two: it would '
     'otherwise pass), No_PTAprob. Not_a_candidate_<filter>: record added by clonal rescue.', 'never'),
    ('PASS_BASIS (String)', 'What decided pass / not pass, before known variants and fail flags.',
     'Dioscuri (class supported or contradicted, outside copy-number regions) or PTAprob (<= cutoff).', 'added records'),
    ('PTATO_CLONAL_RESCUE (Flag)', 'Not PASS in this cell, but PASS in >= 2 other cells of the batch and with variant reads here.',
     'Lower confidence than PASS. PTATO_STATUS is unchanged. Not in the filtered VCF. Only if clonal_rescue is on.',
     'not rescued'),
    ('PTATO_RESCUE_ANCHORS (Integer)', 'Number of cells of the batch where the variant is PASS.',
     'More cells = stronger support. Depends on which cells were processed together.', 'not rescued'),
]
PTAPROB = [
    ('PTATO_PTAPROB (Float)', 'PTAprob of the call, from the random forest.', 'Higher = more likely a PTA artefact.', 'no model; added records'),
    ('PTATO_PTAPROB_MODEL (Integer)', 'Which of the three values of FORMAT/PTAprob was used.', '1, else 2, else 3.', 'as above'),
    ('PTATO_CUTOFF (Float)', 'PTAprob cutoff of this cell.', 'Same value on every record of the cell.', 'added records'),
    ('PTATO_PASS_PTAPROB (Integer)', 'PTAprob alone, before Dioscuri, known variants and fail flags.',
     '1 = at or below the cutoff. 0 with PASS_BASIS=Dioscuri and PASS: rescued by Dioscuri. 1 with Dioscuri_contradicted: '
     'removed by Dioscuri.', 'added records'),
    ('PTATO_CONTEXT (String)', 'Trinucleotide context and substitution, pyrimidine strand.', 'e.g. A[C>T]G.',
     'no valid context'),
]
DIOSCURI = [
    ('DIOSCURI_CLASS (String)', 'Linked-read class used for the decision.',
     'supported / intermediate / contradicted. intermediate: PTAprob decides.', 'no linked-read evidence'),
    ('DIOSCURI_DS (Float)', 'Score: linked-read evidence that the call is a true mutation.',
     'Phred scale (10: P(artefact) 0.1); < 1 = contradicted.', 'as above'),
    ('DIOSCURI_DSP (Float)', 'Probability that the call is an artefact (prior chosen by [Dioscuri] artefact_prior).',
     '0 to 1. Lower = better.', 'as above; no model'),
    ('DIOSCURI_CLASS_SINGLE, DIOSCURI_DSP_SINGLE', 'Class and probability with one artefact prior per cell.',
     'For comparison or another filtering rule.', 'as above'),
    ('DIOSCURI_CLASS_CONTEXT, DIOSCURI_DSP_CONTEXT', 'The same with separate priors for C>T at CpG, other C>T and other SNVs.',
     'Default: these equal DIOSCURI_CLASS / DSP.', 'as above'),
    ('DIOSCURI_DSN (Integer)', 'Informative germline heterozygous SNPs.', 'More = more independent evidence.', 'as above'),
    ('DIOSCURI_DSB (Integer)', 'Informative haplotype blocks.', 'DS is the mean over them.', 'as above'),
    ('DIOSCURI_DSF (Integer)', 'Informative fragments (read pairs).', 'Few fragments limit DS.', 'as above'),
    ('DIOSCURI_DSD (Float)', 'Discordant fraction on the mutated haplotype.', 'About 0 for a true mutation, about 0.5 for a '
     'typical artefact.', 'as above'),
    ('DIOSCURI_CNV (String)', 'Copy-number / LOH region of the cell containing the call.', 'PTAprob decides here.',
     'outside such regions'),
]
FORMAT = [
    ('GT, GQ, PL', 'GATK genotype, genotype quality and likelihoods.', 'GQ is used by the SMuRF cell filters.', ''),
    ('AD, DP', 'GATK allele depths (REF, ALT) and read depth.', '', ''),
    ('CAD, CS, VAF', 'Allele counts and variant allele fraction used by SMuRF, and their source.', 'CS: AD or BAM.', ''),
    ('FT', 'SMuRF filter of this cell.', 'PASS, or e.g. LowGQ / LowCov on rescue-added records.', ''),
    ('PTAprob (3 Floats)', 'The three random forest values.', 'PTATO_PTAPROB is the one used.', 'added records'),
    ('PS, PGT, PID', 'Phasing from GATK / SHAPEIT.', '', 'unphased'),
]
SITE = [
    ('GNOMAD_COMMON (Integer)', 'Allele is common in gnomAD (faf95_grpmax >= 0.001).', '1: never PASS (Known_variant).', 'not common'),
    ('GATK_1000G_PON (Flag)', 'In the GATK panel of normals.', 'Never PASS (Fail_flag).', 'not in it'),
    ('STRATIFICATION (String)', 'Difficult genomic regions overlapped (segmental duplications, low mappability, repeats ...).',
     'Information only; use to restrict analyses.', 'no region'),
    ('SBS57_CANDIDATE (Flag), HOMOPOLYMER_LEN (Integer)', 'T substitution in a poly-T of >= 10 bases; homopolymer length.',
     'Possible sequencing artefact; flag only.', 'not in one'),
    ('CLONAL_ / SUBCLONAL_ / PASS_QC_ / FAIL_QC_ / ABSENT_ SAMPLES and CONTROLS (+ _NAMES)', 'SMuRF counts of cells and controls per category.',
     '"Clonal" here means the VAF within one cell. It is unrelated to clonal rescue.', ''),
    ('CSQ, dbNSFP_*', 'Consequence annotation (VEP) and dbNSFP / ClinVar fields.', 'Format given in the header line.', ''),
    ('QD, MQ, FS, SOR, VQSLOD, ...', 'GATK site metrics and annotations.', 'See the header lines.', ''),
]
COLUMNS = [
    ('FILTER (column 7)', 'Site-level filter from upstream calling and SMuRF.',
     'NOT the PTATO decision: PASS here includes calls PTATO rejects. Select on INFO/PTATO_STATUS.', ''),
]
HEADERS = [
    ('##PTATO_version', 'Pipeline version.'), ('##PTAprobCutoff', 'Cutoff used (linked-read and cosine values).'),
    ('##PTATO_DioscuriOverride, DioscuriRescued, DioscuriRemoved', 'Whether Dioscuri decides, and how many calls it changed.'),
    ('##PTATO_DioscuriCNV, DioscuriPurity', 'Calls left to PTAprob in copy-number regions; admixture estimate and warning.'),
    ('##PTATO_KnownVariantExcluded, FailFlagExcluded', 'Calls that would pass but are known variants / flagged.'),
    ('##PTATO_ClonalRescue', 'Rescue settings and counts for this cell (absent when the step is off).'),
]
RECIPES = [
    ('PASS calls (as in the filtered VCF)', 'bcftools view -i \'INFO/PTATO_STATUS="PASS"\' IN.vcf.gz'),
    ('PASS plus clonally rescued (needs a run with clonal rescue)', 'bcftools view -i \'INFO/PTATO_STATUS="PASS" || INFO/PTATO_CLONAL_RESCUE=1\' IN.vcf.gz'),
    ('PTAprob alone (ignore Dioscuri; other rules kept)',
     'bcftools view -i \'INFO/PTATO_PASS_PTAPROB=1\' IN.vcf.gz | bcftools view -e \'INFO/GNOMAD_COMMON=1 || INFO/GATK_1000G_PON=1\''),
    ('PASS without the C>T calls that only Dioscuri rescued',
     'bcftools view -i \'INFO/PTATO_STATUS="PASS"\' IN.vcf.gz | bcftools view -e \'INFO/PASS_BASIS="Dioscuri" && '
     'INFO/PTATO_PASS_PTAPROB=0 && INFO/PTATO_CONTEXT~"C>T"\''),
]


def check():
    defined = set()
    with open(os.path.join(ROOT, 'bin', 'functions', 'annotate.R')) as f:
        defined |= set(re.findall(r'^\s*c\("([A-Z_]+)", "1"', f.read(), re.M))
    with open(os.path.join(ROOT, 'bin', 'ptato_clonal_rescue.py')) as f:
        defined |= set(re.findall(r"\('(PTATO_[A-Z_]+)', '[01]'", f.read()))
    listed = set(re.findall(r'[A-Z][A-Z_]+', ' '.join(r[0] for r in DECISION + PTAPROB + DIOSCURI)))
    if defined - listed or len(defined) < 20:
        sys.exit('make_vcf_fields_pdf: not in the tables: ' + ', '.join(sorted(defined - listed)))


class Doc:
    def __init__(self):
        self.pages = []
        self.new()

    def new(self):
        self.fig = plt.figure(figsize=(11.69, 8.27))
        first = not self.pages
        self.fig.text(0.04, 0.96, TITLE, fontsize=16 if first else 11, weight='bold', va='top')
        self.fig.text(0.96, 0.02, 'Source: docs/make_vcf_fields_pdf.py. Updated %s. Page %d' % (UPDATED, len(self.pages) + 1),
                      fontsize=7.5, ha='right')
        self.pages.append(self.fig)
        self.y = 0.9

    def para(self, text):
        wrapped = textwrap.fill(text, 165)
        self.fig.text(0.04, self.y, wrapped, fontsize=9, va='top', linespacing=1.35)
        self.y -= 0.022 * (wrapped.count('\n') + 1) + 0.015

    def table(self, title, header, rows, widths):
        def wrap(values):
            return [textwrap.fill(v, max(10, int(w * 842 / 4.9) - 2), break_long_words=True) for v, w in zip(values, widths)]
        cells = [wrap(r) for r in rows]
        heights = [0.0172 * max(c.count('\n') + 1 for c in row) + 0.014 for row in cells]
        if self.y - 0.07 - heights[0] < 0.05:
            self.new()

        def head():
            self.fig.text(0.04, self.y, title, fontsize=11.5, weight='bold', va='top')
            self.y -= 0.035
            x = 0.04
            for h, w in zip(header, widths):
                self.fig.text(x, self.y, h, fontsize=8.5, weight='bold', va='top')
                x += w
            self.y -= 0.028
        head()
        for row, height in zip(cells, heights):
            if self.y - height < 0.045:
                self.new()
                head()
            self.fig.lines.append(plt.Line2D([0.04, 0.96], [self.y + 0.008] * 2, color='#d9d9d9', lw=0.6,
                                             transform=self.fig.transFigure))
            x = 0.04
            for j, (c, w) in enumerate(zip(row, widths)):
                self.fig.text(x, self.y, c, fontsize=8, va='top', linespacing=1.3, color='#1f5f99' if j == 0 else '#000000',
                              weight='bold' if j == 0 else 'normal')
                x += w
            self.y -= height
        self.y -= 0.03

    def save(self, path):
        with PdfPages(path, metadata={'CreationDate': None}) as pdf:
            for f in self.pages:
                pdf.savefig(f)
                plt.close(f)


def main():
    check()
    plt.rcParams['pdf.fonttype'] = 42
    plt.rcParams['text.parse_math'] = False
    d = Doc()
    d.para('<out_dir>/ptato/snvs/<cell>/<run>.<cell>.snvs.ptato.vcf.gz holds every SNV candidate of the cell with the '
           'values behind its PASS decision, so that other filtering rules can be applied without re-running. The '
           '.filtered.vcf.gz file is its PTATO_STATUS=PASS subset. Variants rejected for a cell by SMuRF are not in the file, '
           'except those added by clonal rescue ("added records": they have no PTAprob or Dioscuri values).')
    d.table('Column to watch', FH, COLUMNS, FW)
    d.table('The decision (INFO)', FH, DECISION, FW)
    d.table('Random forest (INFO)', FH, PTAPROB, FW)
    d.table('Linked reads, Dioscuri (INFO)', FH, DIOSCURI, FW)
    d.table('Per-cell values (FORMAT)', FH, FORMAT, FW)
    d.table('Site annotations (INFO)', FH, SITE, FW)
    d.table('PTATO header lines', ('Line', 'Contents'), HEADERS, (0.4, 0.52))
    d.table('Selecting calls (bcftools)', ('Wanted', 'Command'), RECIPES, (0.27, 0.65))
    d.save(OUT)
    print('written: %s (%d pages)' % (OUT, len(d.pages)))


if __name__ == '__main__':
    main()
