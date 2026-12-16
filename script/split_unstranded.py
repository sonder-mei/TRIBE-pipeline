import os,sys
import re
import collections
from argparse import ArgumentParser
from bx.bitset import *
from bx.intervals import *
import pysam

def splitbam(inputfile,refgtf,output_fwd_bam, output_rev_bam,q_cut=30):
    samfile = pysam.Samfile(inputfile,'rb')
    print("The outputs are:")
    print(output_fwd_bam)
    print(output_rev_bam)
    fwd_handle = pysam.AlignmentFile(
        output_fwd_bam, "wb", template=samfile)
    rev_handle = pysam.AlignmentFile(
        output_rev_bam, "wb", template=samfile)
    if len(samfile.header) ==0:
        print("BAM/SAM file has no header section. Exit!", file=sys.stderr)
        sys.exit(1)
        
    gene_ranges={}
    print("Reading reference gene model " + refgtf + ' ...', end=' ', file=sys.stderr)
    for line in open(refgtf,'r'):
        try:
            if line.startswith(('#','track','browser')):
                continue  
                # Parse fields from gene tabls
            fields = line.split('\t')
            chrom = fields[0]        
            txStart  = int(fields[3]) - 1
            txEnd    = int( fields[4] )
            strand    = fields[6]
            # chrom     = fields[0]
            # txStart  = int( fields[1] )
            # txEnd    = int( fields[2] )
            # geneName      = fields[3]
            # strand    = fields[5]
        except:
            print("[NOTE:inputfile must be gtf-file] skipped this line: " + fields[6], file=sys.stderr)
            continue
        if chrom not in gene_ranges:
            gene_ranges[chrom]=Intersecter()
        gene_ranges[chrom].insert(txStart,txEnd,strand)                                                 
    print("Done", file=sys.stderr)          
    print("Loading SAM/BAM file ... ", file=sys.stderr)
    
    count=0
    plus=0
    minus=0
    for aligned_read in samfile.fetch():
        if aligned_read.is_qcfail:                      #skip low quanlity
            continue
        if aligned_read.is_duplicate:           #skip duplicate read
            continue
        if aligned_read.is_secondary:           #skip non primary hit
            continue
        if aligned_read.is_unmapped:            #skip unmap read
            continue                
        if aligned_read.mapq < q_cut:
            continue                                                                                                                
        
        tid = aligned_read.reference_id
        chrom = samfile.get_reference_name(tid)
        if aligned_read.is_paired:
            if aligned_read.is_reverse:
                map_strand = '-'
            else:
                map_strand = '+'
            readStart = aligned_read.pos
            readEnd = readStart + aligned_read.qlen
            if chrom in gene_ranges:
                tmp= set(gene_ranges[chrom].find(readStart,readEnd))
                if len(tmp) == 0: 
                    continue
                strand_from_gene = ':'.join(tmp)    
                count += 1
                # if (((strand_from_gene == "+") and (map_strand == '+')) or ((strand_from_gene == "-") and (map_strand == '-'))):
                #     sense += 1
                #     fwd_handle.write(aligned_read) 
                # elif (((strand_from_gene == "+") and (map_strand == '-')) or ((strand_from_gene == "-") and (map_strand == '+'))):
                #     antisense += 1
                #     rev_handle.write(aligned_read)
                if strand_from_gene == "+":
                    plus += 1
                    fwd_handle.write(aligned_read) 
                elif strand_from_gene == "-":
                    minus += 1
                    rev_handle.write(aligned_read)
                # else:
                #     print(f"strand from gene is: {strand_from_gene}")
    print(f"Total counts are: {count}")
    print(f"fwd strands are: {plus}")
    print(f"rev strands are: {minus}")
    
    samfile.close()
    fwd_handle.close()
    rev_handle.close()
    print(output_fwd_bam)
    return 0
                    
def main(argv=None):
    try:
        # Setup argument parser
        parser = ArgumentParser(description="split unstrand bam file")
        
        parser.add_argument(
            "-i", "--input",
            dest="input_bam",
            help="sorted rmdup bam file for filtering",
            required=True
        )
        parser.add_argument(
            "-f", "--output-forward",
            dest="output_fwd_bam",
            help="output forward strand only bams",
            default="-",
            required=False
        )
        parser.add_argument(
            "-r", "--output-reverse",
            dest="output_rev_bam",
            help="output reverse strand only bams",
            default="-",
            required=False
        )
        parser.add_argument(
            "--refgtf",
            dest="gtf_file",
            help="reference gtf file ",
            required=True
        )

        # Process arguments

        args = parser.parse_args()
        inputfile = args.input_bam
        refgtf = args.gtf_file

        if args.output_fwd_bam != '-':
            output_fwd_bam = args.output_fwd_bam
        else:
            output_fwd_bam = os.path.splitext(inputfile)[0] + '.fwd.bam'

        if args.output_rev_bam != '-':
            output_rev_bam = args.output_rev_bam
        else:
            output_rev_bam = os.path.splitext(inputfile)[0] + '.rev.bam'
        # os.makedirs(os.path.splitext(output_fwd_bam)[0], exist_ok=True)
        splitbam(inputfile,refgtf,output_fwd_bam, output_rev_bam,q_cut=30)

    except Exception as e:
        print(e)
        exit(1)


if __name__ == "__main__":
    sys.exit(main())
                
