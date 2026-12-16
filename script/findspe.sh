grep -v "chrom," ${snakemake_input}|sed -r 's/("([^"]*)")?,/\2\t/g' \
|awk '{print $1,$2,$3,$8,$7,$6}' OFS='\t'|sort -k 1,1 -k2,2n \
> ${snakemake_output}