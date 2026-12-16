#!~/miniconda3/envs/sailor1.2.0/bin/python
"""
选择每个基因中最长的转录本，将编辑位点的相对位置映射到该转录本上；
每个基因按区域分为 5’ UTR, CDS, 3’ UTR三部分，分别计算单一样本下所有基因在 3 个区域的相对丰度；生成 2 幅图，
分别代表是否按编辑次数对每个编辑位点加权。两幅图均根据测序深度进行了标准化处理。在同一个样本中的所有编辑位点被分
成了30 个 bin最后使用三次样条插值算法将每个 bin 中的位点总数连成光滑曲线。
"""

from argparse import ArgumentParser
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import numpy as np
import os
import matplotlib.patches as mpatches
import glob
import re
from scipy.interpolate import make_interp_spline, BSpline
import numpy
import matplotlib as mpl

nbins = 30
datapoints = 300

mpl.rcParams['svg.fonttype'] = 'none'
mpl.rcParams['svg.hashsalt'] = 'hello'
plt.rcParams['pdf.fonttype'] = 42
# prefix = 'hg38'

def extract_n(label):
    match = re.search(r'n=(\d+)', label)
    return int(match.group(1)) if match else 0
def plot_unscaled_hist(series, label, color, ax, ax2=None, alpha=0.5, datapoints=datapoints, nbins=nbins, hist_alpha=0.1, seq_depth=10000000):
    # sns.distplot(
    #     series,
    #     ax=ax,
    #     kde=False,
    #     hist_kws={"density":False, "alpha":0},
    #     bins=nbins,
    #     color=color,
    # )

    legend_patch = mpatches.Patch(color=color, label=label)
    n, bins = np.histogram(series, bins=nbins)
    n = np.append(n, 0)
    n = n/seq_depth*10000000
    power = n
    T = bins
    xnew = np.linspace(T.min(), T.max(), datapoints) #300 represents number of points to make between T.min and T.max

    #power_smooth = spline(T, power, xnew) # rom scipy.interpolate import spline
    spl = make_interp_spline(T, power, k=3) # from scipy.interpolate import make_interp_spline, BSpline
    power_smooth = spl(xnew)
    ax.plot(xnew, power_smooth, alpha=0.7, label=label, color=color)
    # ax.legend(fontsize = 12,bbox_to_anchor=(1.3, 1), loc='upper right')
    return ax, legend_patch


########################################################################step2_data
def main():
    parser = ArgumentParser(description="metaplot:(cv filtering)")
    parser.add_argument("--metaplot_dir", help="file where for metaplot file", required=True, type=str)
    parser.add_argument("--input_dir", help="file where for metaplot processed file", required=True, type=str)
    parser.add_argument("--mapinfo", help="mapping information of samples", required=True, type=str)
    parser.add_argument("--confidence_value", help="confidence value filtering for edits",
                        required=True, type=str)
    parser.add_argument("--rootdir", help="rootdir to save output files",
                        required=True, type=str)
    parser.add_argument("--sample_date", help="date for sample to distinguish different samples",
                        required=True, type=str)
    parser.add_argument("--figure_out", help="output file where the figure files will all go.", required=False,
                        type=str, default=None)
    parser.add_argument("--species", help="species name of your samples", required=True, type=str)
    parser.add_argument("--editing_type", help="ag or ct", required=True, type=str)
    

    args = parser.parse_args()
    metaplot_dir = args.metaplot_dir
    input_dir = args.input_dir
    mapinfo = args.mapinfo
    rootdir = args.rootdir
    sampletime = args.sample_date
    figure_out = args.figure_out
    conf = args.confidence_value
    prefix = args.species
    editing_type = args.editing_type
    
    # creat folder if not exist
    if not os.path.exists(figure_out):
        os.makedirs(figure_out)
    sample_APO = glob.glob(os.path.join(input_dir, f"before_rescale_*.rel_*_cv{conf}*"))########only replicate1 
    # sample_APO = glob.glob(os.path.join(input_dir, "before_rescale_"+ sampledate +"*1.rel_*"))########only replicate1
    sample_APO = ''.join(sample_APO)
    sample_APO = re.findall(r"before_rescale_(.+?).rel_", sample_APO)
    print(sample_APO)
    ##sort
    sample_APO.sort() 
    sample_APO_num=len(sample_APO)
    mapinfo = pd.read_csv(mapinfo, sep='\t', header=0, index_col=0)
    
    ########################################################################step1_define color
    colors = sns.color_palette("bright", sample_APO_num)   
    
    ########################################################################step3_plot
    #####################APO
    sample_APO_anno = []
    sample_APO_anno_plot = []
    sample_APO_anno_plot2 = []
    
    fig, ax = plt.subplots(figsize=(12, 9))
    fig2, ax2 = plt.subplots(figsize=(12, 9))
    
    for x in range(len(sample_APO)):
        sample_APO_anno_temp = pd.read_csv(input_dir + "before_rescale_" + sample_APO[x] + ".rel_locationt_annot_cv" + conf + ".sort.annotated.dist.measures.csv", sep=',')
        sample_APO_anno.append(sample_APO_anno_temp)
        
        dist = pd.read_csv(f"{rootdir}/{sampletime}/{sample_APO[x]}_result/{editing_type}/metaplot_conffilter/{sample_APO[x]}_annot_STAR.im.cv{conf}.sort.annotated.dist.measures.txt", sep='\t',header=0)
        sample_edits_times=pd.read_csv(f"{rootdir}/{sampletime}/{sample_APO[x]}_result/{editing_type}/im_path/{sample_APO[x]}_STAR.im.annotated",sep='\t',usecols=[0,2,4],index_col=(0,1),names=('chr','coord','nums'))
        sample_edits_times.iloc[:, 0] = sample_edits_times.iloc[:, 0].apply(lambda x: x.split(',')[0])
        dist['length']=dist['utr5_size']+dist['utr3_size']+dist['cds_size']
        dist = dist.loc[dist.groupby(['chr','coord'])['length'].idxmax()]
        dist = dist.set_index(['chr','coord'])
        sample_edits_number = pd.concat([dist,sample_edits_times],join='inner',axis=1).iloc[:,[2,13]]
        series = np.repeat(sample_edits_number.iloc[:,0].values,sample_edits_number.iloc[:,1].astype(float).astype(int).values)
    
        ######plot
        _, sample_APO_anno_plot_temp = plot_unscaled_hist(
            series=sample_APO_anno_temp,
            label= sample_APO[x] + f',n={sample_APO_anno_temp.shape[0]}, depth={mapinfo.loc[sample_APO[x], "uniquely_mapped_reads"]}',
            color=colors[x],
            ax=ax,
            alpha=0.9
            )
    
        sample_APO_anno_plot.append(sample_APO_anno_plot_temp)
        
        _, sample_APO_anno_plot_temp2 = plot_unscaled_hist(
        series=series,
        label= sample_APO[x] + f' n={len(series)},depth={mapinfo.loc[sample_APO[x], "uniquely_mapped_reads"]}',
        color=colors[x],
        ax=ax2,
        alpha=0.9,
        seq_depth=mapinfo.loc[sample_APO[x], 'uniquely_mapped_reads']
        )
        sample_APO_anno_plot2.append(sample_APO_anno_plot_temp2)
    
    sample_APO_anno_plots = [sample_APO_anno_plot, sample_APO_anno_plot2]
    for i,axes in enumerate([ax, ax2]):
        handles_labels = [(h, h.get_label()) for h in sample_APO_anno_plots[i]]
        handles_labels_sorted = sorted(handles_labels, key=lambda x: extract_n(x[1]), reverse=True)
        sorted_handles, sorted_labels = zip(*handles_labels_sorted)
        legend = axes.legend(handles=sorted_handles, labels=sorted_labels, loc='upper left', fontsize=12, bbox_to_anchor=(1, 1))
        axes.set_xlim(0, 3)
        axes.set_xlabel("5'UTR/CDS/3'UTR Metagene")
        axes.axvline(1, alpha=0.3)
        axes.axvline(2, alpha=0.3)
    
    # plt.tight_layout()  
    # fig.subplots_adjust(right=0.8)
    # fig2.subplots_adjust(right=0.8)
      
    ax.set_ylabel("Editing sites number (scaled)")
    ax2.set_ylabel("Editing events number (scaled)")
    
    fig.suptitle("Number of editing sites(conf>={}) intersecting {} genes".format(conf, prefix))
    fig2.suptitle("Number of edits(conf>={})".format(conf))
    fig2.savefig(os.path.join(figure_out, sampletime +"_metagene_conf{}_{}_total_edits.pdf".format(conf, prefix)), dpi=300, bbox_inches='tight')
    fig.savefig(os.path.join(figure_out, sampletime +"_metagene_conf{}_{}_genes.rep1.pdf".format(conf, prefix)), dpi=300, bbox_inches='tight')
    
if __name__ == '__main__':
    main()
