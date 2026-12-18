# Drosophila TRIBE pipeline

Snakemake workflow for TRIBE RNA-seq in *Drosophila melanogaster*, based on TRIBE-STAMP 1.2. The dm6 example uses the A-to-G branch. The workflow performs read QC and trimming, STAR alignment, site calling and annotation, and gene-level editing summaries.

## One example dataset

[`example/`](example/) contains one simulated batch with two RBP-labelled libraries, two control-labelled libraries and 80 paired-end reads per library. The bundled miniature reference has artificial genes and known simulated A-to-G edits. The example coordinates are synthetic.

Use a Linux Conda environment with Snakemake 7.16.0, PyYAML and pandas. The workflow uses the tool environments in [`envs/`](envs/).

```bash
conda create -n tribe-snakemake -c conda-forge -c bioconda \
  python=3.10 snakemake=7.16.0 pulp=2.7 pandas pyyaml
conda activate tribe-snakemake
```

From the repository root, run trimming and post-trim QC for one library in the example. Omit `-n` to execute the job.

```bash
snakemake -n --cores 2 --use-conda --conda-frontend conda --conda-prefix work/conda \
  --configfile config/config.example.yaml -- \
  work/results/dm6-demo/Demo-RBP-1_result/after_qc
```

To also build the miniature reference and run alignment and mapping statistics, run:

```bash
snakemake --snakefile example/Snakefile --cores 2 --use-conda \
  --conda-frontend conda --conda-prefix work/conda
bin/tribe-stamp validate --config config/config.example.yaml
snakemake --cores 4 --use-conda --conda-frontend conda --conda-prefix work/conda \
  --configfile config/config.example.yaml -- work/results/dm6-demo/counts_path/statistics.txt
```

The statistics table should contain four sample rows. The reference setup uses the bundled FASTA, GTF, region annotations and empty known-SNP lists to build the STAR index and SQLite database under `work/example-reference/`.

To exercise the default workflow target on the same example, put the compatible Annotator checkout and standalone Biostar214299 JAR in `external/`, then omit the explicit statistics target. You can reuse these tools from an existing TRIBE-STAMP 1.2 installation or obtain them from the upstream projects. The historical JVarkit build uses JDK 11. [Annotator revision](https://github.com/byee4/annotator/tree/a4e2730b14370d1fddf584bb874a9150124120c2) · [Standalone JVarkit build instructions](https://github.com/lindenb/jvarkit/blob/b893e7e/docs/Biostar214299.md#compilation)

```bash
mkdir -p external
git clone https://github.com/byee4/annotator.git external/annotator
git -C external/annotator checkout a4e2730b14370d1fddf584bb874a9150124120c2
git clone https://github.com/lindenb/jvarkit.git external/jvarkit
git -C external/jvarkit checkout b893e7e
(cd external/jvarkit && ./gradlew biostar214299)
cp external/jvarkit/dist/biostar214299.jar external/biostar214299.jar

snakemake --cores 8 --use-conda --conda-frontend conda --conda-prefix work/conda \
  --configfile config/config.example.yaml
```

## Run your data

1. Copy [`config/config.dm6.template.yaml`](config/config.dm6.template.yaml) to `config/run.local.yaml`. Set the run name, input and output paths, editing branch and comparison labels. Run commands from the repository root or use absolute config paths for inputs and outputs.
2. Point `data_tsv` to a sample sheet with the columns in [`example/samples.tsv`](example/samples.tsv). Use the file names `{sample}_R1_001.fastq.gz` and `{sample}_R2_001.fastq.gz` for paired reads.
3. Set the paths to the matched reference FASTA and index, GTF, STAR genome index, known-SNP BED files, annotator SQLite database, region BED and region-size table. Keep the assembly, contig names and annotation release consistent. The dm6 template lists the BDGP6.32 / Ensembl 109 reference filenames used by the source workflow. The addMYC FASTA and GTF are custom reference files.
4. Supply the Annotator Python package at `external/annotator/annotator/` and the standalone Biostar214299 JAR at `external/biostar214299.jar`. If you already have a TRIBE-STAMP 1.2 installation, use its `third_party/annotator_src` and `script/biostar214299.jar`. Set `annotator_dir` and `biostar_jar` to their paths. The workflow expects the standalone Java CLI and the `annotator.annotator` module API. [Annotator](https://github.com/byee4/annotator) · [JVarkit Biostar214299](https://lindenb.github.io/jvarkit/Biostar214299.html)

```bash
bin/tribe-stamp validate --config config/run.local.yaml
snakemake -n --cores 8 --use-conda --conda-frontend conda --conda-prefix work/conda \
  --configfile config/run.local.yaml
```

Omit `-n` when ready to run. SLURM users can use `bin/tribe-stamp run --config config/run.local.yaml --workdir "$PWD" --partition cpu`.

The first release marked STAR intermediate BAMs read-only. To regenerate those BAMs in an existing run directory, restore owner write permission for the specific files or choose a new `outdir`.

## Key outputs

The workflow writes results under `<outdir>/<group>/`. The example uses `work/results/dm6-demo/`. The paths below are relative to that run directory.

### Read QC and alignment

| Path | What to look for |
| --- | --- |
| `<sample>_result/after_qc/*_fastqc.html` | FastQC reports for the trimmed reads. The quick start creates these for `Demo-RBP-1`. The default target also generates raw-read FastQC reports under `<sample>_result/before_qc/`. |
| `counts_path/statistics.txt` | Start here after running the alignment and statistics target. This tab-separated table reports the input read-pair count, the count passed to STAR, and the unique mapping count and rate for each sample. The example should have four sample rows. |
| `<sample>_result/cutadapt_path/<sample>_cutadapt.log` | Cutadapt's sample-level report, including the number of read pairs processed, retained, or discarded. |
| `<sample>_result/align_dir/` | The coordinate-sorted STAR BAM (`*_STAR_Aligned.sortedByCoord.out.bam`) and the per-sample mapping report (`*_STAR_Log.final.out`). |

### Editing results

Run the default target to generate site calls and downstream analyses. In the paths below, `<branch>` is `ag` for A-to-G or `ct` for C-to-T, and `<region>` is `coding` or `noncoding`. Dual mode writes both branches.

| Path | What to look for |
| --- | --- |
| `<sample>_result/<branch>/<region>/edits_filter_out/*_coverage10.csv` | Per-sample filtered editing sites. Start here for genomic coordinates, gene annotations, edited-read counts, site coverage and editing fractions. The filename records the confidence threshold. |
| `<branch>/<region>/downstream/*_edit.reads.div.reads_in_genename_*.csv` | Per-gene, per-sample editing scores (`ES_*`) with the underlying edited-read and total read counts. |
| `<branch>/<region>/downstream/*_epr.coverage_tpm0.0001.csv` | Per-sample EPR summaries. EPR divides the sum of site-level edited-read counts by the gene's read coverage. |
| `<branch>/<region>/downstream/*_edited_genes_fisher.xlsx` and `*_volcano.plot.pdf` | The gene-level Fisher test workbook and volcano plot produced by the experimental-versus-control comparison, when available. |
| `<branch>/metaplot_conffilter/*_metagene_conf*_genes.rep1.pdf` | Metagene plot of edit positions across transcript regions. |
