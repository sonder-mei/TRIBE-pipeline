#!/bin/bash

mkdir ${snakemake_wildcards[outdir]}/${snakemake_wildcards[groupid]}/line_snp/snp_calling
awk '$4=="A" && $5=="G"{print $1"\t"$2-1"\t"$2"\tag"NR"\tNA\t+\t"$0}' \
${snakemake_input} > ${snakemake_wildcards[outdir]}/${snakemake_wildcards[groupid]}/line_snp/snp_calling/${snakemake_wildcards[line]}_tempAG
awk '$4=="T" && $5=="C"{print $1"\t"$2-1"\t"$2"\ttc"NR"\tNA\t-\t"$0}' \
${snakemake_input} > ${snakemake_wildcards[outdir]}/${snakemake_wildcards[groupid]}/line_snp/snp_calling/${snakemake_wildcards[line]}_tempTC

cat ${snakemake_wildcards[outdir]}/${snakemake_wildcards[groupid]}/line_snp/snp_calling/${snakemake_wildcards[line]}_tempAG {snakemake_wildcards[groupid]}/line_snp/snp_calling/${snakemake_wildcards[line]}_tempTC > \
${snakemake_output[ag]}

awk '$4=="C" && $5=="T"{print $1"\t"$2-1"\t"$2"\tag"NR"\tNA\t+\t"$0}' \
${snakemake_input} > ${snakemake_wildcards[outdir]}/${snakemake_wildcards[groupid]}/line_snp/snp_calling/${snakemake_wildcards[line]}_tempCT
awk '$4=="G" && $5=="A"{print $1"\t"$2-1"\t"$2"\ttc"NR"\tNA\t-\t"$0}' \
${snakemake_input} > ${snakemake_wildcards[outdir]}/${snakemake_wildcards[groupid]}/line_snp/snp_calling/${snakemake_wildcards[line]}_tempGA

cat ${snakemake_wildcards[outdir]}/${snakemake_wildcards[groupid]}/line_snp/snp_calling/${snakemake_wildcards[line]}_tempCT {snakemake_wildcards[groupid]}/line_snp/snp_calling/${snakemake_wildcards[line]}_tempGA > \
${snakemake_output[ct]}

rm ${snakemake_wildcards[outdir]}/${snakemake_wildcards[groupid]}/line_snp/snp_calling/${snakemake_wildcards[line]}_temp*
