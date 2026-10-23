#!/usr/bin/env python3
# From BCN_Nadeu_CustomPTAFiltering/5_2_CustomFilter_convertPileup.py (Nadeu lab), unchanged below this line.
import argparse
import statistics

parser  = argparse.ArgumentParser(prog='convert_mpileup', description='''Convert mpileup to custom tsv.''')

parser.add_argument('-i', '--mpileup',
                    dest = "mpileup",
                    action = "store",
                    help = "Path to mpileup input")

parser.add_argument('-o', '--out',
                    dest = "out",
                    action = "store",
                    help = "Path to mpileup output")

parser.add_argument('-r', '--report',
                    dest = "report",
                    action = "store",
                    required = True,
                    choices = ["variants", "SNPs"],
                    help = "Use 'variants' to filter both mutations and SNPs. Use 'SNPs' if running it to pileup SNPs to measure sensitivity (it reports only position with only ref reads and heterozygous SNPs with good coverage and VAF).")

options = parser.parse_args()

I = open(options.mpileup, "r")
O = open(options.out, "w")
O.write("Chrom\tPosition\tRef\tAlt\tDepth\tAlt_depth\tVAF\tNum_reads_F\tNum_reads_R\tForw_SD\tRev_SD\n")

for mLine in I:

    mList = mLine.rstrip("\n").split("\t")
    chrom = mList[0]
    pos = mList[1]
    ref = mList[2]
    depth = mList[3]
    nucList = mList[4]
    bpstartsList = mList[6].split(",")

    if depth == "0": continue
    
    if options.report == "variants": 

        # skip line if all nucleotides are REF
        if nucList.replace(".", "").replace(",", "") == "": continue
        
        # iterate nucleotides and add bpstarts for ACGT in forward and reverse reads
        dict_BP = {"A":[],"a":[],"T":[],"t":[],"C":[],"c":[],"G":[],"g":[]}
        nucIndex = 0
        while nucIndex < len(nucList):
            if nucList[nucIndex] in ("A", "C", "G", "T", "a", "c", "g", "t"):
                dict_BP[nucList[nucIndex]].append(int(bpstartsList[nucIndex]))
            nucIndex += 1
        
        # print mutation info    
        for alt in [n for n in ["A", "C", "G", "T"] if n != ref]:
            if len(dict_BP[alt]) > 0 or len(dict_BP[alt.lower()]) > 0:
                num_reads_F = len(dict_BP[alt])
                num_reads_R = len(dict_BP[alt.lower()])
                alt_depth = num_reads_F + num_reads_R
                vaf = round(alt_depth / float(depth), 4)
                forw_SD = "" if num_reads_F <= 1 else round(statistics.stdev(dict_BP[alt]), 2)
                rev_SD = "" if num_reads_R <= 1 else round(statistics.stdev(dict_BP[alt.lower()]), 2)
                O.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" %(chrom, pos, ref, alt, depth, alt_depth, vaf, num_reads_F, num_reads_R, forw_SD, rev_SD))

    else: # options.report == "SNPs"
        
        ## Force minimum and maximum coverage
        if int(depth) < 15 or int(depth) > 45: continue
        
        ## 1. check homo wild-type
        if nucList.replace(".", "").replace(",", "") == "": 
            num_reads_F = 0
            num_reads_R = 0
            alt_depth = 0
            vaf = 0
            forw_SD = ""
            rev_SD = ""
            O.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" %(chrom, pos, ref, "refOnly", depth, alt_depth, vaf, num_reads_F, num_reads_R, forw_SD, rev_SD))
        
        ## 2. check heterozygous SNPs
        else:
            # iterate nucleotides and add bpstarts for ACGT in forward and reverse reads
            dict_BP = {"A":[],"a":[],"T":[],"t":[],"C":[],"c":[],"G":[],"g":[]}
            nucIndex = 0
            while nucIndex < len(nucList):
                if nucList[nucIndex] in ("A", "C", "G", "T", "a", "c", "g", "t"):
                    dict_BP[nucList[nucIndex]].append(int(bpstartsList[nucIndex]))
                nucIndex += 1
            
            # print mutation info  
            for alt in [n for n in ["A", "C", "G", "T"] if n != ref]:
                if len(dict_BP[alt]) > 0 or len(dict_BP[alt.lower()]) > 0:
                    num_reads_F = len(dict_BP[alt])
                    num_reads_R = len(dict_BP[alt.lower()])
                    alt_depth = num_reads_F + num_reads_R
                    vaf = round(alt_depth / float(depth), 4)
                    if vaf < 0.3 or vaf > 0.7: continue # force heterozygous SNP
                    forw_SD = ""
                    rev_SD = ""
                    O.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" %(chrom, pos, ref, alt, depth, alt_depth, vaf, num_reads_F, num_reads_R, forw_SD, rev_SD))

I.close()
O.close()
