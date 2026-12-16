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
def counts_to_rpkm(feature_counts_table):
    counts = feature_counts_table.iloc[:, 6:]
    lengths = feature_counts_table['Length']
    gene_id = feature_counts_table['gene_id']
    mapped_reads = counts.sum()
    return gene_id, lengths, (counts * pow(10, 9)).div(mapped_reads, axis=1).div(lengths, axis=0)


def counts_to_rpkm_only(feature_counts_table):
    counts = feature_counts_table.iloc[:, 6:]
    lengths = feature_counts_table['Length']
    mapped_reads = counts.sum()
    rpkm = (counts * pow(10, 9)).div(mapped_reads, axis=1).div(lengths, axis=0)
    # rpkm.columns = "rpkm_" + rpkm.columns
    rpkm.rename(columns=lambda x: x.replace('read_counts', 'rpkm'), inplace=True)
    # return pd.DataFrame(data=rkpm)
    return pd.merge(feature_counts_table, rpkm, how='outer', left_index=True, right_index=True)


def counts_to_tpm(counts_table, skip_col=6):
    gene_name, lengths, rpkm = counts_to_rpkm(counts_table)
    tpm = rpkm.div(rpkm.sum()) * pow(10, 6)
    # tpm.columns = "tpm_" + rpkm.columns
    tpm.rename(columns=lambda x: x.replace('read_counts', 'tpm'), inplace=True)  #########change name
    return pd.merge(counts_table, tpm, how='outer', left_index=True, right_index=True)


def utr5_end_epkm(row, total_mapped, colname, window_utr5_end_before, window_utr5_end_after):
    """
    Just like "RPKM" except we're looking at the number of edits (edit_counts).
    edit_counts = total number of edit conversions across a genic region (all exons, or 3'UTR+CDS, or CDS)
    If a read contains multiple C>T conversions, we end up counting it multiple times. Perhaps that's okay?

    windows=min(window_utr5_end_before,utr5_size)+min(win_utr5_end_after,utr3+CDS)
    """

    edit_counts = row[colname]
    utr5_size=row['utr5_size']
    cds_size = row['cds_size']
    utr3_size = row['utr3_size']
    # TODO: utr5 size 是否需要包含 3utr 信息
    window_size = min(abs(window_utr5_end_before), utr5_size) + min(abs(window_utr5_end_after), cds_size + utr3_size)
    if window_size == 0:
        return 0
    else:
        return edit_counts / ((total_mapped / 1000000.) * (window_size / 1000.))


def utr3_st_epkm(row, total_mapped, colname, window_utr3_st_before, window_utr3_st_after):
    """
    Just like "RPKM" except we're looking at the number of edits (edit_counts).
    edit_counts = total number of edit conversions across a genic region (all exons, or 3'UTR+CDS, or CDS)
    If a read contains multiple C>T conversions, we end up counting it multiple times. Perhaps that's okay?

    windows=min(window_utr3_st_before,utr5_size+CDS)+min(win_utr3_st_after,utr3)
    """

    edit_counts = row[colname]
    utr5_size=row['utr5_size']
    cds_size = row['cds_size']
    utr3_size = row['utr3_size']
    window_size = min(abs(window_utr3_st_before),utr5_size+cds_size)+min(abs(window_utr3_st_after),utr3_size)
    if window_size == 0:
        return 0
    else:
        return edit_counts / ((total_mapped / 1000000.) * (window_size / 1000.))


def utr53_mer_epkm(row, total_mapped, colname, window_utr5_end_before, window_utr5_end_after,window_utr3_st_before, window_utr3_st_after):
    """
    Just like "RPKM" except we're looking at the number of edits (edit_counts).
    edit_counts = total number of edit conversions across a genic region (all exons, or 3'UTR+CDS, or CDS)
    If a read contains multiple C>T conversions, we end up counting it multiple times. Perhaps that's okay?

    windows=min(window_utr3_st_before,utr5_size+CDS)+min(win_utr3_st_after,utr3)
    """

    edit_counts = row[colname]
    utr5_size=row['utr5_size']
    cds_size = row['cds_size']
    utr3_size = row['utr3_size']
    window_size = min(abs(window_utr3_st_after),utr3_size) + min(abs(window_utr5_end_before), utr5_size) + min(abs(window_utr3_st_before)+abs(window_utr5_end_after), cds_size)
    if window_size == 0:
        return 0
    else:
        return edit_counts / ((total_mapped / 1000000.) * (window_size / 1000.))



def main():
    parser = ArgumentParser(description="Filtering edits: cv/exon/genenameuniq/freLESS095/coverage10; calculation of EPKM for each gene")
    parser.add_argument("--read_counts",
                        help="read counts for each gene calculated by featurecounts", required=True,
                        default=None)
    parser.add_argument("--edits_file",
                        help="editing sites' csv file", required=True,
                        default=None)
    parser.add_argument("--editing_type",help="\"ag\" or \"ct\"",required=True,default=None)
    parser.add_argument("--group_dir",
                        help="file where for raw edits without snpfiltering with 5'UTR/CDS/3'UTR annotation",
                        required=True, type=str)
    parser.add_argument("--conf", help="confidence score for edits filtering",
                        required=True, type=float, default=0)
    parser.add_argument("--uninduced_control", help="uninduced sample name",
                        required=True, type=str)
    parser.add_argument("--data_out", help="output file directory", required=False,
                        type=str, default=None)
    parser.add_argument("--window_utr5_end_before",
                        help="windows size for calculating EPKM around start/stop codon in the transcript",
                        required=False, type=int, default=None)
    parser.add_argument("--window_utr5_end_after",
                        help="windows size for calculating EPKM around start/stop codon in the transcript",
                        required=False, type=int, default=None)
    parser.add_argument("--window_utr3_st_before",
                        help="windows size for calculating EPKM around start/stop codon in the transcript",
                        required=False, type=int, default=None)
    parser.add_argument("--window_utr3_st_after",
                        help="windows size for calculating EPKM around start/stop codon in the transcript",
                        required=False, type=int, default=None)
    args = parser.parse_args()
    read_counts_filename = args.read_counts
    edits_file = args.edits_file
    editing_type = args.editing_type
    groupdir = args.group_dir
    uninduced_control = args.uninduced_control
    data_out = args.data_out
    conf = args.conf
    window_utr5_end_before = args.window_utr5_end_before
    window_utr5_end_after = args.window_utr5_end_after
    window_utr3_st_before = args.window_utr3_st_before
    window_utr3_st_after = args.window_utr3_st_after

    read_counts = pd.read_csv(read_counts_filename, sep='\t', index_col=0, skiprows=1)
    ########change name
    count_common_name = ['Chr', 'Start', 'End', 'Strand', 'Length', 'gene_id']
    count_sample_name = ''.join(read_counts.columns)
    count_sample_name = re.findall(r"align_dir/(.+?)_STAR_Aligned.out", count_sample_name)
    # count_sample_name = re.findall(r"im_path/(.+?)_STAR_Aligned.out", count_sample_name)
    for i in range(len(count_sample_name)):
        count_sample_name[i] = "read_counts_" + count_sample_name[i]
    read_counts.columns = count_common_name + count_sample_name

    # Filter for genes that were expressed. 0-5 reads min? we'll do this later with a minimal TPM filter.
    # read_counts = read_counts[read_counts[sample_id] > 0]
    print('------------------------------start---------------------------------')
    print('approx. {} genes expressed.'.format(read_counts.shape[0]))

    # ####################################TPM
    # Convert to TPM and filter if necessary
    # FredX2/3 is going to be already filtered, so the difference between our gene set and his will be larger. Let's also perform a cursory filter for expression just to make sure the difference is small.

    min_tpm = 0.000000001  # Just use anything that's expressed, we'll filter mostly based on Fred's dataset.
    min_rpkm = 0

    ############rpkm filtering
    rpkm_counts = counts_to_rpkm_only(
        feature_counts_table=read_counts,
    )

    tpm_counts = counts_to_tpm(
        counts_table=read_counts,
    )
    # rpkm_counts.to_csv(os.path.join(data_out, "{}_rpkm.csv".format(os.path.splitext(os.path.basename(read_counts_filename))[0])), index=True, header=True)
    # tpm_counts.to_csv(os.path.join(data_out, "{}_tpm.csv".format(os.path.splitext(os.path.basename(read_counts_filename))[0])),index=True, header=True)

    # ################################################################################################step1 ready and data
    # annotated_names = ['chrom', 'start', 'end', 'conf', 'cov', 'strand', 'geneid', 'genename', 'region', 'overlap']
    # ###sample name from filefolder
    # sample = glob.glob(os.path.join(groupdir,"*_result"))
    # sample = ''.join(sample)
    # sample = re.findall(rf"{groupdir}/(.+?)_result",sample)
    # print(sample)
    matched = re.search(rf"{groupdir}/(.+?)_result",edits_file)
    x = matched.group(1)
    
    ###snp from uninduced control
    #########################################################################################################step2 for loop for RBP
    # for loop
    num_record = []
    edits_anno_raw_all = []

    # for x in sample:
    print("starting.....")
    print(x)
    ##############snp with 3'utr/cds/5'utr annotation
    edits_anno_raw_nosnpfiltering = pd.read_csv(
        f"{groupdir}/{x}_result/{editing_type}/metaplot_conffilter/{x}_annot_STAR.im.cv{conf}.sort.annotated.dist.measures.txt", sep='\t')
    ###snp after uninduced ctrl del 
    edits = pd.read_csv(edits_file,header=0)
    # edits = pd.read_csv(f"{groupdir}/{x}_result/{editing_type}/edits_filter_out/{x}_edits_{uninduced_control}.del_conf{conf}_exon_genenameuniq_freLESS095_coverage10.csv",
    #                                 header=0)

    # edits.to_csv(os.path.join(data_out, x + "_edits_{}.del_conf{}_exon_genenameuniq_freLESS095_coverage10.csv".format(uninduced_control,conf)), index=False, header=True)

    # ##############################step3
    ###############################merge edits with 5'utr/CDS/3'utr info and edits after filtering
    edit_info = pd.merge(edits, edits_anno_raw_nosnpfiltering, how='inner',
                            left_on=['chrom', 'end', 'genename'], right_on=['chr', 'coord', 'gene_name'])
    edit_info['trans_length'] = edit_info['utr5_size'] + edit_info['cds_size'] + edit_info[
        'utr3_size']  # Determine transcript length

    ###################select transcript with the most largest number of edits
    ###################if same edits, then select transcript with the longest length
    edit_info_trans = pd.DataFrame(edit_info.groupby(['genename', 'refseqID', 'trans_length'], as_index=False)[
                                        'edited_reads_' + x].sum())
    print(f"edit_info_trans_shape: {edit_info_trans.shape}")
    edit_info_trans_editsmax = edit_info_trans.sort_values(
        by=['genename', 'edited_reads_' + x, 'trans_length']).drop_duplicates('genename', keep='last')

    edit_info_longest = edit_info[edit_info['refseqID'].isin(edit_info_trans_editsmax['refseqID'])]  ###最多编辑的转录本
    print(f"head of edit_info_longest: {edit_info_longest.head()}")

    ###############################transcript information
    transcript_annot=edit_info_longest[['gene_name','refseqID','utr5_size','cds_size','utr3_size']]  
    transcript_annot=transcript_annot.sort_values(by=['gene_name','refseqID']).drop_duplicates('gene_name', keep='first')


    ##############distance from start/stop codon is less than window_size bp
    edits_info_window_utr5_end = edit_info_longest.loc[(edit_info_longest['utr5_end'] >= window_utr5_end_before) & (edit_info_longest['utr5_end'] <= window_utr5_end_after)]
    edits_info_window_utr3_st = edit_info_longest.loc[(edit_info_longest['utr3_st'] >= window_utr3_st_before) & (edit_info_longest['utr3_st'] <= window_utr3_st_after)]
    edits_info_window_utr53_mer = edit_info_longest.loc[((edit_info_longest['utr3_st'] >= window_utr3_st_before) & (edit_info_longest['utr3_st'] <= window_utr3_st_after)) |
    ((edit_info_longest['utr5_end'] >= window_utr5_end_before) & (edit_info_longest['utr5_end'] <= window_utr5_end_after))]

    edits_info_window_utr5_end.to_csv(os.path.join(data_out,
                                                    x + "_edits_ctrlSNPdel_cv{}_editsfilter_utr5_end.winbefore{}.after{}.csv".format(
                                                        conf, window_utr5_end_before, window_utr5_end_after)), index=False, header=True)
    edits_info_window_utr3_st.to_csv(os.path.join(data_out,
                                                    x + "_edits_ctrlSNPdel_cv{}_editsfilter_utr3_st.winbefore{}.after{}.csv".format(
                                                        conf, window_utr3_st_before, window_utr3_st_after)), index=False, header=True)
    edits_info_window_utr53_mer.to_csv(os.path.join(data_out,
                                                        x + "_edits_ctrlSNPdel_cv{}_editsfilter_utr53_mer.winutr5{}to{}.utr3{}to{}.csv".format(
                                                            conf, window_utr5_end_before, window_utr5_end_after,window_utr3_st_before, window_utr3_st_after)),
                                            index=False, header=True)


    print(edits_info_window_utr5_end['utr5_end'].min())
    print(edits_info_window_utr5_end['utr5_end'].max())
    print(edits_info_window_utr3_st['utr3_st'].min())
    print(edits_info_window_utr3_st['utr3_st'].max())
    print(edits_info_window_utr53_mer['utr3_st'].min())
    print(edits_info_window_utr53_mer['utr3_st'].max())
    print(edits_info_window_utr53_mer['utr5_end'].min())
    print(edits_info_window_utr53_mer['utr5_end'].max())
    print(edits_info_window_utr53_mer.loc[edits_info_window_utr53_mer['utr3_st']<window_utr3_st_before]['utr5_end'].min())
    print(edits_info_window_utr53_mer.loc[edits_info_window_utr53_mer['utr3_st'] < window_utr3_st_before][
                'utr5_end'].max())
    print(edits_info_window_utr53_mer.loc[edits_info_window_utr53_mer['utr5_end']>window_utr5_end_after]['utr3_st'].min())
    print(edits_info_window_utr53_mer.loc[edits_info_window_utr53_mer['utr5_end'] > window_utr5_end_after][
                'utr3_st'].max())
    # edits_info_window_utr5_end = edit_info_longest.loc[(abs(edit_info_longest['utr5_end']) <= window_size)]
    # edits_info_window_utr3_st = edit_info_longest.loc[(abs(edit_info_longest['utr3_st']) <= window_size)]

    # ##############################step4
    # join the read counts with edit sums
    # by "edit sums" it's not exactly 1:1 with each read, since each read will be counted multiple times for each edit found. We are, however, using mapped reads as a scaling factor.
    # edits.reset_index(inplace=True)
    # #edits['Geneid'] = edits['geneid'].apply(lambda x: x.split('.')[0])  # since we used a mix of GENCODE/ENSEMBL-style annotations, we'll need to make them consistent.
    #########################utr5
    edits_info_window_utr5_end_df = pd.DataFrame(
        edits_info_window_utr5_end.groupby('genename')['edited_reads_' + x].sum())
    edits_info_window_utr5_end_df.head()
    print(edits_info_window_utr5_end_df.shape)
    edits_info_window_utr5_end_df.reset_index(inplace=True)
    edits_info_window_utr5_end_df.set_index('genename', inplace=True)
    #########################utr3
    edits_info_window_utr3_st_df = pd.DataFrame(
        edits_info_window_utr3_st.groupby('genename')['edited_reads_' + x].sum())
    edits_info_window_utr3_st_df.head()
    print(edits_info_window_utr3_st_df.shape)
    edits_info_window_utr3_st_df.reset_index(inplace=True)
    edits_info_window_utr3_st_df.set_index('genename', inplace=True)

    #########################utr5+utr3
    edits_info_window_utr53_mer_df = pd.DataFrame(
        edits_info_window_utr53_mer.groupby('genename')['edited_reads_' + x].sum())
    edits_info_window_utr53_mer_df.head()
    print(edits_info_window_utr53_mer_df.shape)
    edits_info_window_utr53_mer_df.reset_index(inplace=True)
    edits_info_window_utr53_mer_df.set_index('genename', inplace=True)


    # #######################################################################################################step5 reads counts
    # Read in read counts file
    # read_counts = pd.read_csv("F:/wxz/szy/MGI-seq/RBP_RNA_editing2/14_featurecounts/data/editing1245_diff.RBP.reads.counts.txt", sep='\t', index_col=0, skiprows=1)
    # sample id selecting (should be changed)
    sample_id = x
    total_mapped = read_counts["read_counts_" + sample_id].sum()
    # 8747508

    print('total mapped reads: {}'.format(total_mapped))
    # total mapped reads: 8747508
    read_counts.head()

    print("Before filtering for TPM value of {}: {}".format(min_tpm, tpm_counts.shape[0]))
    # Before filtering for TPM value of 1e-11: 60651
    filtered_tpm_counts = tpm_counts.loc[(tpm_counts["tpm_" + sample_id] >= min_tpm)]
    print("After filtering for TPM value of {}: {}".format(min_tpm, filtered_tpm_counts.shape[0]))
    # After filtering for TPM value of 1e-11: 28150
    filtered_tpm_counts = filtered_tpm_counts[['gene_id', 'Length', "read_counts_" + sample_id, "tpm_" + sample_id]]
    filtered_tpm_counts.head()

    print("Before filtering for rpkm value of {}: {}".format(min_rpkm, rpkm_counts.shape[0]))
    # Before filtering for rpkm value of 1e-11: 60651
    filtered_rpkm_counts = rpkm_counts.loc[(rpkm_counts["rpkm_" + sample_id] >= min_rpkm)]
    print("After filtering for rpkm value of {}: {}".format(min_rpkm, filtered_rpkm_counts.shape[0]))
    filtered_rpkm_counts_num = filtered_rpkm_counts.shape[0]
    # After filtering for rpkm value of 1e-11: 28150
    filtered_rpkm_counts = filtered_rpkm_counts[
        ['gene_id', 'Length', "read_counts_" + sample_id, "rpkm_" + sample_id]]
    filtered_rpkm_counts.head()

    # ######################################step6
    ps = 1
    # (ps)eudocount value 1
    # calculate EPKM
    # adding (ps)eudocount here to make log transformation do-able.
    # ps = 1  # min(polysome_rpkm_x3[polysome_rpkm_x3 > .0].min(axis=1).dropna())

    ########################utr5_end
    read_edit_counts_utr5_end = pd.merge(filtered_rpkm_counts, edits_info_window_utr5_end_df[['edited_reads_' + x]],
                                            how='outer', left_index=True,
                                            right_index=True)
    print(read_edit_counts_utr5_end.shape[0])
    # 28875
    print(read_edit_counts_utr5_end['edited_reads_' + x].min())
    print(read_edit_counts_utr5_end['edited_reads_' + x].max())
    read_edit_counts_utr5_end.fillna(0, inplace=True)
    # some genes maybe length==0
    read_edit_counts_utr5_end = read_edit_counts_utr5_end[read_edit_counts_utr5_end['Length'] > 0]
    # (# of Edited Counts (from SAILOR)) / ((total mapped read counts/10^6)*(Gene length/1000))
    # total_mapped = read_edit_counts_utr5_end[sample_id].sum()
    # print(total_mapped)
    # 8747508
    read_edit_counts_utr5_end_trans=pd.merge(read_edit_counts_utr5_end, transcript_annot,
                                            how='left', left_index=True,
                                            right_on=['gene_name'])
    ###################noted: some genes with rpkm but no edits will be annotated as having 0 5'utr/cds/3'utr size
    read_edit_counts_utr5_end_trans.fillna(0, inplace=True)

    ###############edits sum in region
    read_edit_counts_utr5_end_trans_total_edits=read_edit_counts_utr5_end_trans['edited_reads_' + x].sum()

    read_edit_counts_utr5_end_trans['epkm_' + x] = read_edit_counts_utr5_end_trans.apply(utr5_end_epkm, axis=1, args=(read_edit_counts_utr5_end_trans_total_edits, 'edited_reads_' + x, window_utr5_end_before, window_utr5_end_after))
    read_edit_counts_utr5_end_trans['epkm_' + x + '+ps'] = read_edit_counts_utr5_end_trans['epkm_' + x] + ps
    read_edit_counts_utr5_end_trans.head()

    # #####################################
    # log2 poly rpkm vs log2 epkm
    # Hopefully there is good correlation between our "EPKM" and Fred's X3 PolyA RNA RPKM.
    read_edit_counts_utr5_end_trans['l2epkm_' + x + '+ps'] = np.log2(read_edit_counts_utr5_end_trans['epkm_' + x + '+ps'])
    read_edit_counts_utr5_end_trans['l2rpkm_' + x + '+ps'] = np.log2(read_edit_counts_utr5_end_trans["rpkm_" + sample_id] + ps)
    read_edit_counts_utr5_end_trans['total_edits'] = read_edit_counts_utr5_end_trans_total_edits
    read_edit_counts_utr5_end_trans.to_csv(os.path.join(data_out,
                                                    x + "_edits_ctrlSNPdel_cv{}_editsfilter_utr5_end.winbefore{}.after{}_epkmeditssum.csv".format(
                                                        conf, window_utr5_end_before, window_utr5_end_after)), index=False, header=True)

    ########################utr3_st
    read_edit_counts_utr3_st = pd.merge(filtered_rpkm_counts, edits_info_window_utr3_st_df[['edited_reads_' + x]],
                                            how='outer', left_index=True,
                                            right_index=True)
    print(read_edit_counts_utr3_st.shape[0])
    read_edit_counts_utr3_st_num = read_edit_counts_utr3_st.shape[0]
    # 28875
    print(read_edit_counts_utr3_st['edited_reads_' + x].min())
    print(read_edit_counts_utr3_st['edited_reads_' + x].max())
    read_edit_counts_utr3_st.fillna(0, inplace=True)
    # some genes maybe length==0
    read_edit_counts_utr3_st = read_edit_counts_utr3_st[read_edit_counts_utr3_st['Length'] > 0]
    # (# of Edited Counts (from SAILOR)) / ((total mapped read counts/10^6)*(Gene length/1000))
    # total_mapped = read_edit_counts_utr3_st[sample_id].sum()
    print(total_mapped)
    # 8747508
    read_edit_counts_utr3_st_trans=pd.merge(read_edit_counts_utr3_st, transcript_annot,
                                            how='left', left_index=True,
                                            right_on=['gene_name'])

    ###################noted: some genes with rpkm but no edits will be annotated as having 0 5'utr/cds/3'utr size
    read_edit_counts_utr3_st_trans.fillna(0, inplace=True)

    ###############edits sum in region
    read_edit_counts_utr3_st_trans_total_edits=read_edit_counts_utr3_st_trans['edited_reads_' + x].sum()


    read_edit_counts_utr3_st_trans['epkm_' + x] = read_edit_counts_utr3_st_trans.apply(utr3_st_epkm, axis=1, args=(read_edit_counts_utr3_st_trans_total_edits, 'edited_reads_' + x, window_utr3_st_before, window_utr3_st_after))
    read_edit_counts_utr3_st_trans['epkm_' + x + '+ps'] = read_edit_counts_utr3_st_trans['epkm_' + x] + ps
    read_edit_counts_utr3_st_trans.head()

    # #####################################
    # log2 poly rpkm vs log2 epkm
    # Hopefully there is good correlation between our "EPKM" and Fred's X3 PolyA RNA RPKM.
    read_edit_counts_utr3_st_trans['l2epkm_' + x + '+ps'] = np.log2(read_edit_counts_utr3_st_trans['epkm_' + x + '+ps'])
    read_edit_counts_utr3_st_trans['l2rpkm_' + x + '+ps'] = np.log2(read_edit_counts_utr3_st_trans["rpkm_" + sample_id] + ps)
    read_edit_counts_utr3_st_trans['total_edits'] = read_edit_counts_utr3_st_trans_total_edits
    read_edit_counts_utr3_st_trans.to_csv(os.path.join(data_out,
                                                    x + "_edits_ctrlSNPdel_cv{}_editsfilter_utr3_st.winbefore{}.after{}_epkmeditssum.csv".format(
                                                        conf, window_utr3_st_before, window_utr3_st_after)), index=False, header=True)

    ########################utr53_mer
    read_edit_counts_utr53_mer = pd.merge(filtered_rpkm_counts, edits_info_window_utr53_mer_df[['edited_reads_' + x]],
                                        how='outer', left_index=True,
                                        right_index=True)
    print(read_edit_counts_utr53_mer.shape[0])
    read_edit_counts_utr53_mer_num = read_edit_counts_utr53_mer.shape[0]
    # 28875
    print(read_edit_counts_utr53_mer['edited_reads_' + x].min())
    print(read_edit_counts_utr53_mer['edited_reads_' + x].max())
    read_edit_counts_utr53_mer.fillna(0, inplace=True)
    # some genes maybe length==0
    read_edit_counts_utr53_mer = read_edit_counts_utr53_mer[read_edit_counts_utr53_mer['Length'] > 0]
    # (# of Edited Counts (from SAILOR)) / ((total mapped read counts/10^6)*(Gene length/1000))
    # total_mapped = read_edit_counts_utr53_mer[sample_id].sum()

    print(total_mapped)
    # 8747508
    read_edit_counts_utr53_mer_trans = pd.merge(read_edit_counts_utr53_mer, transcript_annot,
                                                how='left', left_index=True,
                                                right_on=['gene_name'])

    ###################noted: some genes with rpkm but no edits will be annotated as having 0 5'utr/cds/3'utr size
    read_edit_counts_utr53_mer_trans.fillna(0, inplace=True)

    ###############edits sum in region
    read_edit_counts_utr53_mer_trans_total_edits = read_edit_counts_utr53_mer_trans['edited_reads_' + x].sum()

    read_edit_counts_utr53_mer_trans['epkm_' + x] = read_edit_counts_utr53_mer_trans.apply(utr53_mer_epkm, axis=1, args=(
    read_edit_counts_utr53_mer_trans_total_edits, 'edited_reads_' + x, window_utr5_end_before, window_utr5_end_after,window_utr3_st_before, window_utr3_st_after))
    read_edit_counts_utr53_mer_trans['epkm_' + x + '+ps'] = read_edit_counts_utr53_mer_trans['epkm_' + x] + ps
    read_edit_counts_utr53_mer_trans.head()

    # #####################################
    # log2 poly rpkm vs log2 epkm
    # Hopefully there is good correlation between our "EPKM" and Fred's X3 PolyA RNA RPKM.
    read_edit_counts_utr53_mer_trans['l2epkm_' + x + '+ps'] = np.log2(
        read_edit_counts_utr53_mer_trans['epkm_' + x + '+ps'])
    read_edit_counts_utr53_mer_trans['l2rpkm_' + x + '+ps'] = np.log2(
        read_edit_counts_utr53_mer_trans["rpkm_" + sample_id] + ps)
    read_edit_counts_utr53_mer_trans['total_edits'] = read_edit_counts_utr53_mer_trans_total_edits
    read_edit_counts_utr53_mer_trans.to_csv(os.path.join(data_out,
                                                        x + "_edits_ctrlSNPdel_cv{}_editsfilter_utr53_mer.winutr5{}to{}.utr3{}to{}_epkmeditssum.csv".format(
                                                            conf, window_utr5_end_before, window_utr5_end_after,window_utr3_st_before, window_utr3_st_after)),
                                            index=False, header=True)

    print("well done")


if __name__ == '__main__':
    main()

