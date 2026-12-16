#!~/miniconda3/envs/python3.10/bin/python
from argparse import ArgumentParser
from argparse import RawDescriptionHelpFormatter
import numpy as np
import pandas as pd
import os
import glob
from tqdm import trange
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
import re

##############################step0 function

##########rpkm/tpm and filtering

def rpearson(condition1, condition2):
    return stats.pearsonr(condition1, condition2)[0]

def r2spearman(x, y):
    return stats.spearmanr(x, y)[0] ** 2


def main():
    parser = ArgumentParser(description="filtering edits: cv05/exon/genenameuniq/freLESS095/coverage10")
    #parser.add_argument("--edits_aftersnpfiltering_dir", help="file where for raw edits after snpfiltering", required=True, type=str)
    parser.add_argument("--input", help="input file", required=True, type=str)
    parser.add_argument("--conf", help="conf for edits filtering",
                        required=True, type=float, default=0)
    parser.add_argument("--sampletime", help="date for sample to distinguish different samples",
                        required=True, type=str)
    parser.add_argument("--uninduced_control", help="date for sample to distinguish different samples",
                        required=True, type=str)
    parser.add_argument("--data_out", help="output file where the filtered edits files will all go.", required=False,
                        type=str, default=None)
    parser.add_argument("--sample_type", help="single deaminase or dual deaminase(optional: Single/Dual_ADAR/Dual_APOBEC)", required=False,
                        type=str, default=None)
    parser.add_argument("--gene_type", help="coding or noncoding", required=False,
                        type=str, default="coding")



    args = parser.parse_args()
    # edits_dir = args.edits_aftersnpfiltering_dir
    input_file=args.input
    conf = args.conf
    x = args.sampletime
    uninduced_control = args.uninduced_control
    data_out = args.data_out
    sample_type=args.sample_type
    gene_type=args.gene_type

    sample_type_format='balabala'
    if sample_type == "Single":
        sample_type_format = ""
    elif  sample_type == "Dual_ADAR":
        sample_type_format = "_agtc"
    elif sample_type == "Dual_APOBEC":
        sample_type_format = "_ctga"
    else :
        print("please type in your sample type!")
    
    if gene_type == "coding":
        regions = ['5utr','CDS', '3utr', 'stop_codon', 'start_codon']
    elif gene_type == "noncoding":
        regions = ["miRNA","noncoding_exon"]

    # ################################################################################################step1 ready and data
    annotated_names = ['chrom', 'start', 'end', 'conf', 'cov', 'strand', 'geneid', 'genename', 'region', 'overlap']
    ####sample name from filefolder
    ###snp from HCT116 KO control
    ##sample = glob.glob(os.path.join(edits_dir, "220826*.noDDX6kowtsnp.bed"))
    # sample = glob.glob(os.path.join(edits_dir, "{}*_STAR.im.annotated.{}_del{}.bed".format(sampletime,uninduced_control,sample_type_format)))
    # sample = ''.join(sample)
    # sample = re.findall(r"snp_removal/(.+?)_STAR", sample)

    ###snp from uninduced control
    #########################################################################################################step3 for loop for RBP
    # for loop
    # for x in sample:
        ###snp from uninduced control
    print("edits after SNP removal:")
    # edits = pd.read_csv(edits_dir + x + "_STAR.im.annotated." + uninduced_control + "_del" + sample_type_format + ".bed", sep='\t',
    #                              names=annotated_names)
    edits = pd.read_csv(input_file, sep='\t',names=annotated_names)
    del edits['overlap']
    print(edits.shape)
    # 142,895

    ##########conf
    # If we want to filter for conf first, this is where we do it
    print("conf filtering:")
    conf = conf
    edits = edits[edits['conf'] >= conf]
    print(edits.shape[0])
    # 142,895
    # see region counts
    edits['region'].value_counts()


    ##########region
    print("region(exon) filtering:")
    # regions = ['CDS']
    # when need all region, make it unused
    edits = edits[edits['region'].isin(regions)]
    print(edits.shape[0])


    ###remove ambigous
    print("remove edits with ambigous genes annotation:")
    edits = edits.loc[edits.genename.apply(lambda x: len(x.split(','))) == 1]
    print(edits.shape[0])

    # Get the number of reads that were edited (C>T conversion) summed across all genes
    edits['edited_reads_' + x] = edits['cov'].apply(lambda x: int(float(x.split(',')[0])))
    edits['edited_coverage_' + x] = edits['cov'].apply(lambda x: int(float(x.split(',')[1])))
    edits['edited_freq_' + x] = edits['edited_reads_' + x] / edits['edited_coverage_' + x]

    ##########coverge >10; eidts<0.95
    print("coverage>=10&freq<0.95:")
    edits = edits[edits['edited_coverage_' + x] >= 10]
    print(edits.shape[0])
    edits = edits[edits['edited_freq_' + x] < 0.95]
    print(edits.shape[0])
    edits.to_csv(os.path.join(data_out, x + "_edits_{}.del{}_conf{}_{}_genenameuniq_freLESS095_coverage10.csv".format(uninduced_control,sample_type_format,conf,gene_type)), index=False, header=True)



if __name__ == '__main__':
    main()
