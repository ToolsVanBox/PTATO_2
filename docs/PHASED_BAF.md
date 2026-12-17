# What is a "phased BAF"?

A short note on the BAF panel in the copy-number plots (`bin/ptato_cnv.py`, `bin/ptato_cnv_batch.py`).

## BAF

At a position where a person is heterozygous, one chromosome copy (from one parent) carries allele A and the other
carries allele B. The **B-allele frequency (BAF)** is the share of reads that show the alternative allele:

    BAF = alternative reads / all reads

With both copies present equally, BAF is about 0.5. With one copy lost (loss of heterozygosity, LOH), it is 0 or 1.
With three copies (two of one parent, one of the other), it is about 1/3 or 2/3.

## Why plain BAF is noisy in PTA single cells

- Each site has few reads.
- PTA amplifies the two copies unevenly, so a single site can be far from 0.5 in a normal region.

Single sites therefore form a wide cloud, and the 1/3 and 2/3 bands of a gain disappear in it.

Averaging neighbouring sites does not help on its own. At one site the extra copy may carry the alternative allele
(2/3), at the next the reference allele (1/3). The average of the two is 0.5, the same as a normal region.

## Phasing

**Phasing** works out which alleles sit together on the same chromosome copy (the same *haplotype*). PTATO does this
with SHAPEIT5, using the germline genotypes and a reference panel of 1000 Genomes haplotypes. We take the phase from
the bulk normal sample.

For every heterozygous site we then know which allele belongs to haplotype 1. So instead of counting "alternative"
reads, we count "haplotype 1" reads and add them up over all sites in a 100 kb bin:

    phased BAF = haplotype 1 reads (all sites in the bin) / all reads (all sites in the bin)

Example, three sites in a region with an extra copy of haplotype 1:

| Site | Haplotype 1 carries | Reference reads | Alternative reads | Plain BAF | Haplotype 1 reads |
|---|---|---|---|---|---|
| 1 | alternative | 4 | 8 | 0.67 | 8 |
| 2 | reference | 8 | 4 | 0.33 | 8 |
| 3 | alternative | 3 | 6 | 0.67 | 6 |

Plain BAF averages to 0.56. Phased BAF is 22 / 33 = **0.67**.

## How to read the plot

| Phased BAF of the bins | Meaning |
|---|---|
| one band around 0.5 | both haplotypes present equally |
| two bands, near 1/3 and 2/3 | one haplotype has an extra copy |
| two bands, near 0 and 1 | one haplotype is missing (LOH) |

## Two things to keep in mind

1. **"Haplotype 1" is only a local label.** Statistical phasing is sometimes wrong from one site to the next (a
   *switch error*). After a switch, haplotype 1 and 2 swap names. This is why the bands jump between top and bottom,
   and why the caller uses only the distance from 0.5. It does not tell us which parent gained or lost.
2. **A switch inside a bin weakens that bin.** The two halves cancel and pull the value towards 0.5. How often this
   happens in our data has not been measured yet.

Bins need at least 5 phased sites. Sites that are not in the reference panel are not phased and are not used here.
