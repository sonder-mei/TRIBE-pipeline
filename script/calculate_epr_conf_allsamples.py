#!~/miniconda3/envs/python3.10/bin/python
from argparse import ArgumentParser
import numpy as np
import pandas as pd
import os
import glob
import re

pd.set_option('display.max_columns',None)
pd.set_option('display.max_rows', None)
def counts_to_rpkm(feature_counts_table):
    counts = feature_counts_table.iloc[:, 6:]
    lengths = feature_counts_table['Length']
    gene_id = feature_counts_table['gene_id']
    mapped_reads = counts.sum()
    return gene_id, lengths, (counts * pow(10, 9)).div(mapped_reads, axis=1).div(lengths, axis=0)

def counts_to_tpm(counts_table, skip_col=6):
    gene_name, lengths, rpkm = counts_to_rpkm(counts_table)
    tpm = rpkm.div(rpkm.sum()) * pow(10, 6)
    # tpm.columns = "tpm_" + rpkm.columns
    tpm.rename(columns=lambda x: x.replace('reads', 'tpm'), inplace=True)  #########change name
    return pd.merge(counts_table, tpm, how='outer', left_index=True, right_index=True)

def main():
    parser = ArgumentParser(description="filtering edits: cv05/exon/genenameuniq/freLESS095/coverage10")
    parser.add_argument("--input_list", help="input file list", required=True, nargs='+')
    parser.add_argument("--coverage",help="read coverage counts for each gene calculated by featurecounts", 
                        required=True,default=None)
    parser.add_argument("--output", help="output epr file", required=True,
                        type=str, default=None)
    
    args = parser.parse_args()
    input_list=args.input_list
    coverage=args.coverage
    output=args.output
    
    count_sample_name=[]
    cover=pd.read_csv(coverage,sep='\t',index_col=0,skiprows=1)
    count_common_name = ['Chr', 'Start', 'End', 'Strand', 'Length', 'gene_id']
    sample_name = ''.join(cover.columns)
    sample_name = re.findall(r"im_path/(.+?)_STAR_Aligned.out", sample_name)
    for sample in sample_name:
        count_sample_name.append("reads_" + sample)
    cover.columns = count_common_name + count_sample_name
    tpm_counts = counts_to_tpm(counts_table=cover,)
    print(tpm_counts.iloc[:2])

    epr_list=[]
    # print()
    for sample in sample_name:
        edits_file = list(filter(lambda s: sample in s, input_list))
        if len(edits_file) == 1:
            edits = edits_file[0]
        else:
            print(f"sample is {sample}")
            print("matched files are:")
            print(edits_file)
            print("match failure!")
        edits = pd.read_csv(edits,header=0)
        edits = pd.DataFrame(edits.groupby(['genename'])['edited_reads_'+sample].sum())
        edits.rename(columns={'edited_reads_'+sample: 'sum_edits_'+sample}, inplace=True)
        print(f"{sample} edits shape is: {edits.shape}")
        print(f"Before tpm filtering, the num of genes is: {cover.shape[0]}")
        filtered_cover = cover.loc[tpm_counts[(tpm_counts["tpm_" + sample] >= 0.0001)].index,
                                   f"reads_{sample}"]
        print(f"After filtering, the num is: {filtered_cover.shape[0]}")
        epr = pd.merge(filtered_cover,edits,how='left',
                       left_index=True,right_index=True)
        epr['epr_'+sample] = epr['sum_edits_'+sample] / epr['reads_'+sample]
        print("*"*71)
        print(f"for sample {sample}, the epr table like:")
        print(epr.shape)
        print(epr.head())
        epr_list.append(epr)
    
    epr_all_samples=pd.concat(epr_list,axis=1,join='outer')
    epr_all_samples.to_csv(output,index=True,header=True)

if __name__ == '__main__':
    main()
        
        

        
        
        
        

        