# HCT116 LSM14A HyperTRIBE example

This is the human HCT116 LSM14A–ADAR2dd comparison from the TRIBE-STAMP 1.2 example. The [sample sheet](samples.tsv) lists two induced LSM14A–ADAR2dd libraries and two induced ADAR2dd-only controls. [Sun et al., 2025](https://doi.org/10.1038/s41467-025-64848-3) · [GEO GSE279284](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279284)

| Sample in the workflow | Group | GEO sample | SRA run |
| --- | --- | --- | --- |
| `HCT116_induced_ADAR2dd-control-1` | Control | GSM8565753 | SRR30952214 |
| `HCT116_induced_ADAR2dd-control-2` | Control | GSM8565754 | SRR30952213 |
| `HCT116_induced_LSM14A-ADAR2dd-1` | LSM14A | GSM8565796 | SRR30952139 |
| `HCT116_induced_LSM14A-ADAR2dd-2` | LSM14A | GSM8565797 | SRR30952138 |

## Read the published editing scores

The published table reports edited-read counts, gene read counts and ES values for all four libraries. For example, `AACS` has 17/407 and 28/664 edited reads in the two LSM14A libraries, giving editing scores of 4.18% and 4.22%. The two controls have 0/783 and 0/754 edited reads. This illustrates an editing signal present in both LSM14A replicates. The table comes from the original study. [Download the published editing scores](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE279nnn/GSE279284/suppl/GSE279284_HCT116_induced_LSM14A-ADAR2dd_Editing_score.txt.gz)

## Run the example

From the repository root, download the four paired-end runs from ENA. The eight compressed FASTQ files total about 13 GB. The filenames below match the sample sheet.

```bash
(
  set -e
  mkdir -p data/hct116/reads
  while read -r run bucket sample; do
    for mate in 1 2; do
      output="data/hct116/reads/${sample}_R${mate}_001.fastq.gz"
      if [ ! -s "$output" ]; then
        curl --fail --location --retry 3 \
          "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR309/${bucket}/${run}/${run}_${mate}.fastq.gz" \
          --output "$output.part"
        mv "$output.part" "$output"
      fi
    done
  done <<'RUNS'
SRR30952214 014 HCT116_induced_ADAR2dd-control-1
SRR30952213 013 HCT116_induced_ADAR2dd-control-2
SRR30952139 039 HCT116_induced_LSM14A-ADAR2dd-1
SRR30952138 038 HCT116_induced_LSM14A-ADAR2dd-2
RUNS
)
```

Follow the [installation instructions](../../README.md#installation), then copy the [human template](../../config/config.hg38.template.yaml) to `config/hct116.local.yaml`. Point its reference entries to the GRCh38/GENCODE v37 bundle from TRIBE-STAMP 1.2 or prepare matching files as described in [Run your data](../../README.md#run-your-data). The template already points to this example's FASTQ directory and sample sheet.

```bash
cp config/config.hg38.template.yaml config/hct116.local.yaml
# Update reference paths in config/hct116.local.yaml for your installation.
bin/tribe-stamp validate --config config/hct116.local.yaml
snakemake -n --cores 8 --use-conda --conda-frontend conda --conda-prefix work/conda \
  --configfile config/hct116.local.yaml
```

Omit `-n` to run the workflow. With the template defaults, results go to `work/results/hct116-lsm14a/`. Use the [output guide](../../README.md#key-outputs) to find the site calls, gene-level tables and plots.

The example runs with the induced ADAR2dd-only controls and known-SNP filtering. The original protocol additionally used repeat-index alignment and a cell-line background SNP filter. To enable these options, supply a repeat STAR index and set `if_star1: true`. Supply a matched A-to-G background BED in each row's `linesnp` field, set `knownline` to `true` for those rows, and set `if_rmback: true` in the config.
