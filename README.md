# Drosophila TRIBE pipeline

Snakemake workflow for TRIBE RNA-seq in *Drosophila melanogaster*, based on TRIBE-STAMP 1.2. The dm6 example uses the A-to-G branch. The workflow performs read QC and trimming, STAR alignment, site calling and annotation, and gene-level editing summaries.

## One example dataset

[`example/`](example/) contains one simulated dm6 batch with two RBP-labelled libraries and two control-labelled libraries. Each library has 80 paired-end reads simulated from reference exon sequence. It is suitable for checking input naming, QC, trimming and alignment. Editing and differential results require biological reads with sufficient coverage and edits.

Use a Linux Conda environment with Snakemake 7.16.0, PyYAML and pandas. The workflow uses the tool environments in [`envs/`](envs/).

```bash
conda create -n tribe-snakemake -c conda-forge -c bioconda \
  python=3.10 snakemake=7.16.0 pulp=2.7 pandas pyyaml
conda activate tribe-snakemake
```

From the repository root, run trimming and post-trim QC for one library in the example. Omit `-n` to execute the job.

```bash
snakemake -n --cores 2 --use-conda --conda-prefix work/conda \
  --configfile config/config.example.yaml -- \
  work/results/dm6-demo/Demo-RBP-1_result/after_qc
```

## Run your data

1. Copy [`config/config.example.yaml`](config/config.example.yaml) to `config/run.local.yaml`. Set the run name, input and output paths, editing branch and comparison labels. Run commands from the repository root or use absolute config paths for inputs and outputs.
2. Point `data_tsv` to a sample sheet with the columns in [`example/samples.tsv`](example/samples.tsv). Use the file names `{sample}_R1_001.fastq.gz` and `{sample}_R2_001.fastq.gz` for paired reads.
3. Set the paths to the matched reference FASTA and index, GTF, STAR genome index, known-SNP BED files, annotator SQLite database, region BED and region-size table. Keep the assembly, contig names and annotation release consistent. The example paths refer to the dm6 BDGP6.32 / Ensembl 109 references used by the source workflow. The addMYC FASTA and GTF are custom reference files.
4. Supply the annotator Python package at `external/annotator/annotator/` and the standalone Biostar214299 JAR at `external/biostar214299.jar`. To use a different installation, set `annotator_dir` to the directory containing the `annotator` package and set `biostar_jar` to the JAR path. The workflow expects the original standalone Java CLI and the `annotator.annotator` module API. [Annotator](https://github.com/byee4/annotator) · [JVarkit Biostar214299](https://lindenb.github.io/jvarkit/Biostar214299.html)

```bash
bin/tribe-stamp validate --config config/run.local.yaml
snakemake -n --cores 8 --use-conda --conda-prefix work/conda \
  --configfile config/run.local.yaml
```

Omit `-n` when ready to run. The default target writes into `<outdir>/<group>/`, with per-sample editing tables under `<sample>_result/ag/` and gene-level outputs under `ag/{coding,noncoding}/downstream/`. SLURM users can use `bin/tribe-stamp run --config config/run.local.yaml --workdir "$PWD" --partition cpu`.
