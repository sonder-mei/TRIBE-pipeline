#!/bin/bash

awk -F, 'NR>1{print $1"\t"$3"\t"$7}' ${snakemake_input} \
|tr -d '\r'| grep "+" | sed 's/+/G/g' | awk '{print $0"\tAGmutation"NR}' OFS="\t" \
> ${snakemake_output}