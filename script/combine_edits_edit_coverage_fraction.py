#!~/app/miniconda3/envs/sailor/bin/python
from argparse import ArgumentParser
from argparse import RawDescriptionHelpFormatter
import glob
import os
import glob
import pandas as pd
import numpy as np



parser = ArgumentParser(description="reformat edits")
parser.add_argument("--input_dir",help="input dir",required=True,default=None)
parser.add_argument("--output_dir",help="output dir",required=True,default=None)
parser.add_argument("--sampleID",help="sampleID",required=True,default=None)


args = parser.parse_args()
input_dir=args.input_dir
output_dir=args.output_dir
sampleID=args.sampleID





#fwd=sorted(glob.glob(os.path.join(input_dir, '221130_DDX6-hADAR2DD-induced-2*.fwd.*.bed')))
#fwd=sorted(glob.glob(os.path.join(input_dir, '221018*.fwd.sorted.rmdup.readfiltered.formatted.varfiltered.snpfiltered.ranked.bed')))
fwd=sorted(glob.glob(os.path.join(input_dir, sampleID+'_STAR_Aligned.out.fwd.sorted.rmdup.readfiltered*.ranked.bed')))
#fwd=sorted(glob.glob(os.path.join(input_dir, sampleID+'*.fwd.sorted.rmdup.readfiltered.formatted.varfiltered.snpfiltered.ranked.bed')))

print(len(fwd))
print(fwd)


def filter_bed(df, conf_level):
    """
    Filters the bed file given a conf level. We don't really use this score anymore since we're now scoring by edit fraction.
    """
    return df[df['conf'] >= conf_level]

def get_rev(fwd_file):
    """
    (fwd) and (rev) bed files are identically named except for the 'fwd' and 'rev' annotation.
    So it's easy to, given the fwd_file name, return the corresponding rev_file 
    """
    return fwd_file.replace(
        '.fwd.',
        '.rev.'
    )
#        '.fwd.sorted.rmdup.readfiltered.formatted.varfiltered.snpfiltered.ranked.bed',
#        '.rev.sorted.rmdup.readfiltered.formatted.varfiltered.snpfiltered.ranked.bed'
#    )

def get_combined_bedfile_name(fwd_file):
    """
    Really just re-formats the name to be shorter and remove the 'fwd' annotation.
    We'll be using the returned string as the new 'merged' name
    """
    return fwd_file.replace('.fwd.sorted.rmdup.readfiltered','').replace('.formatted.varfiltered.snpfiltered.ranked.bed','.bed')
    #return fwd_file.replace('.fwd.sorted.rmdup.readfiltered.formatted.varfiltered.snpfiltered.ranked.bed','.bed')


#def get_combined_bedfile_name(fwd_file):
#    """
#    Really just re-formats the name to be shorter and remove the 'fwd' annotation. 
#    We'll be using the returned string as the new 'merged' name
#    """
#    return fwd_file.replace('.fwd.sorted.rmdup.readfiltered.formatted.varfiltered.snpfiltered.ranked.bed','.bed')

def concat_bedfiles(fwd_file, rev_file):
    """
    Combines two native SAILOR fwd and rev bedfiles
    """
    common_header = ['chrom','start','end','info','conf','strand']
    fwd = pd.read_csv(fwd_file, sep='\t', names=common_header)
    rev = pd.read_csv(rev_file, sep='\t', names=common_header)
    return pd.concat([fwd, rev])

def get_number_edited_reads(row):
    """
    SAILOR reports the total coverage and edit fraction in the 'info' column.
    Use these two numbers to get the number of edited reads.
    """
    total_reads, edit_type, fraction = row['info'].split('|')
    return round(int(total_reads) * float(fraction))

def label_cov_info(row):
    """
    returns the num_edited and total_coverage as a concatenated string.
    """
    return "{},{}".format(row['num_edited'], row['total_coverage'])



#progress = tnrange(len(fwd))
for f in fwd:
    try:
        output_file = os.path.join(
            output_dir, 
            os.path.basename(get_combined_bedfile_name(f))
        )
        if not os.path.exists(output_file):
            df = concat_bedfiles(f, get_rev(f))
            df['total_coverage'] = df['info'].apply(lambda x: int(x.split('|')[0]))
            df['num_edited'] = df.apply(get_number_edited_reads, axis=1)
            df['name_col'] = df.apply(label_cov_info, axis=1)
            df[['chrom','start','end','conf','name_col','strand']].to_csv(
                output_file, 
                sep='\t', 
                index=False, 
                header=False
            )
    except ValueError:
        print(f)
#    progress.update(1)



#
##merge the (readfilted) BAM files
#fwd_bam_files = sorted(glob.glob(os.path.join(input_dir, '*.fwd.*readfiltered.bam')))
#print(len(fwd_bam_files))
#
#cmds = []
#for fwd in fwd_bam_files:
#    
#    rev = fwd.replace(
#        '.fwd.sorted.rmdup.readfiltered.bam',
#        '.rev.sorted.rmdup.readfiltered.bam'
#    )
#    merged = os.path.join(
#        output_dir, os.path.basename(fwd).replace(
#            '.fwd.sorted.rmdup.readfiltered.bam',
#            '.merged.sorted.rmdup.readfiltered.bam'
#        )
#    )
#    merged_sorted = os.path.join(
#        output_dir, os.path.basename(fwd).replace(
#            '.fwd.sorted.rmdup.readfiltered.bam',
#            '.merged.sorted.rmdup.readfiltered.sorted.bam'
#        )
#    )
#    if not os.path.exists(merged_sorted):
#        assert os.path.exists(rev)
#        cmd = 'module load samtools;samtools merge -f {} {} {};'.format(
#            merged,
#            fwd,
#            rev
#        )
#        cmd += 'samtools sort {} > {};'.format(merged, merged_sorted)
#        cmd += 'samtools index {}'.format(merged_sorted)
#        cmds.append(cmd)
#
#
#







