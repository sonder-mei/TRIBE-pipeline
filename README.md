# TRIBE and TRIBE-STAMP RNA-seq pipeline

A Snakemake workflow for TRIBE and TRIBE-STAMP RNA-seq, based on TRIBE-STAMP 1.2. It trims and checks reads, aligns them with STAR, calls and annotates RNA editing sites, and summarizes editing by gene and sample. Start with the [bundled Drosophila example](#bundled-drosophila-example) or choose a [reference configuration](#choose-a-reference-configuration) for your organism.

## How TRIBE works

TRIBE uses RNA editing to record the RNA targets of an RNA-binding protein (RBP). An RBP fused to the catalytic domain of ADAR can mark adenosines near where it binds by converting them to inosines. Inosine is read as G in the sequencing data, so the workflow looks for A-to-G changes on the transcript strand. The edited position marks a nearby editable base, and locating the exact binding site requires independent evidence. [McMahon et al., 2016](https://pubmed.ncbi.nlm.nih.gov/27040499/)

STAMP uses APOBEC1 to mark RNAs through C-to-U editing, which appears as C-to-T in sequencing data. TRIBE-STAMP can use both signatures to track two RBP-associated RNA populations in the same experiment. This workflow reports the branches separately. Set `type` to `ag` for A-to-I, `ct` for C-to-U, or `dual` to analyze both. Testing whether two edits occur on the same RNA molecule requires read-level co-occurrence analysis. [Flamand et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9732904/)

## Public HCT116 example

The [HCT116 HyperTRIBE example](example/hct116/) compares two LSM14A–ADAR2dd libraries with two ADAR2dd-only controls from the public GSE279284 dataset. Follow the example to download the four paired-end libraries, run the A-to-G workflow with the human GRCh38 template, or inspect the published editing score table directly. [Sun et al., 2025](https://doi.org/10.1038/s41467-025-64848-3) · [GEO GSE279284](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279284)

## Installation

Use a Linux Conda environment with Snakemake 7.16.0, PyYAML and pandas. The workflow uses the tool environments in [`envs/`](envs/).

```bash
conda create -n tribe-snakemake -c conda-forge -c bioconda \
  python=3.10 snakemake=7.16.0 pulp=2.7 pandas pyyaml
conda activate tribe-snakemake
```

For editing calls and downstream outputs, put the compatible Annotator checkout and standalone Biostar214299 JAR in `external/`. You can reuse these tools from an existing TRIBE-STAMP 1.2 installation or obtain them from the upstream projects. The historical JVarkit build uses JDK 11. [Annotator revision](https://github.com/byee4/annotator/tree/a4e2730b14370d1fddf584bb874a9150124120c2) · [Standalone JVarkit build instructions](https://github.com/lindenb/jvarkit/blob/b893e7e/docs/Biostar214299.md#compilation)

```bash
mkdir -p external
git clone https://github.com/byee4/annotator.git external/annotator
git -C external/annotator checkout a4e2730b14370d1fddf584bb874a9150124120c2
git clone https://github.com/lindenb/jvarkit.git external/jvarkit
git -C external/jvarkit checkout b893e7e
(cd external/jvarkit && ./gradlew biostar214299)
cp external/jvarkit/dist/biostar214299.jar external/biostar214299.jar
```

## Bundled Drosophila example

[`example/`](example/) contains read pairs from the `Tral_dm6_ADAR_2` Drosophila run, with two Tral–ADAR libraries and two ADAR-only controls. The pairs were recovered from the primary paired alignments in the run’s STAR BAMs around three sites in `RpL6`, `CG4038` and `hpRNA--CR32207`. The FASTQs keep the observed sequences and base qualities and use reassigned read names. They reflect trimming already applied in the original run.

The example is enriched for the selected loci to keep the editing workflow runnable on a small set of reads. Its coverage and editing scores apply to this subset. The reference contains the corresponding dm6 intervals with coordinates rebased to each excerpt. [Sample sheet](example/samples.tsv) · [Source intervals](example/reference/source_intervals.tsv)

From the repository root, run trimming and post-trim QC for one library in the example. Omit `-n` to execute the job.

```bash
snakemake -n --cores 2 --use-conda --conda-frontend conda --conda-prefix work/conda \
  --configfile config/config.example.yaml -- \
  work/results/tral-dm6-example/Tral-ADAR-1_result/after_qc
```

To build the dm6 reference excerpts and run alignment and mapping statistics, run:

```bash
snakemake --snakefile example/Snakefile --cores 2 --use-conda \
  --conda-frontend conda --conda-prefix work/conda
bin/tribe-stamp validate --config config/config.example.yaml
snakemake --cores 4 --use-conda --conda-frontend conda --conda-prefix work/conda \
  --configfile config/config.example.yaml -- work/results/tral-dm6-example/counts_path/statistics.txt
```

The statistics table should contain four sample rows. The STAR index and SQLite database are built from the bundled FASTA and GTF under `work/example-dm6-reference/`. The region annotations and known-SNP lists use the same excerpt coordinates.

After installing Annotator and Biostar214299, run the default target to generate editing tables and plots for the example.

```bash
snakemake --cores 8 --use-conda --conda-frontend conda --conda-prefix work/conda \
  --configfile config/config.example.yaml
```

## Choose a reference configuration

| Organism | Reference and annotation | Configuration template |
| --- | --- | --- |
| Human (*Homo sapiens*) | GRCh38 / GENCODE v37 | [`config.hg38.template.yaml`](config/config.hg38.template.yaml) |
| Mouse (*Mus musculus*) | GRCm39 / GENCODE M34 | [`config.mm39.template.yaml`](config/config.mm39.template.yaml) |
| Fruit fly (*Drosophila melanogaster*) | dm6, BDGP6.32 / Ensembl 109 | [`config.dm6.template.yaml`](config/config.dm6.template.yaml) |

The paths in the templates follow the TRIBE-STAMP 1.2 reference bundles. The default filenames refer to custom FASTA and GTF files with added construct sequences (`add.APOBEC`, `add.EGFP`, or `addMYC`). Supply your own matching reference files and adjust the paths for the assembly and constructs used in your experiment. For another organism, copy a template and replace the reference files with the corresponding files in the same formats.

## Run your data

1. Copy the template for your reference to `config/run.local.yaml`. Set the run name, input and output paths, editing branch and comparison labels. Use `species` as the organism or assembly label in plot filenames. Run commands from the repository root or use absolute config paths for inputs and outputs.
2. Point `data_tsv` to a sample sheet with the columns in [`example/samples.tsv`](example/samples.tsv). Use the file names `{sample}_R1_001.fastq.gz` and `{sample}_R2_001.fastq.gz` for paired reads. Set `experimental_label`, `control_label` and `strand_mode` for the experiment. Check library orientation before comparing editing scores. The gene-counting rules currently use reverse-stranded featureCounts (`-s 2`).
3. Set the paths to the reference FASTA, GTF, STAR genome index, annotator SQLite database, region BED and region-size table. Place the FASTA index (`.fai`) next to the FASTA. Use a GTF with gene and transcript annotations, including the `gene_id` and `gene_name` fields used for counting. In `known_snp`, put the A-to-G BED first and the C-to-T BED second. The C-to-T branch reads the second entry even in `ct` mode. Keep the assembly, contig names and annotation release consistent across these files.
4. Supply the Annotator Python package at `external/annotator/annotator/` and the standalone Biostar214299 JAR at `external/biostar214299.jar`. If you already have a TRIBE-STAMP 1.2 installation, use its `third_party/annotator_src` and `script/biostar214299.jar`. Set `annotator_dir` and `biostar_jar` to their paths. The workflow expects the standalone Java CLI and the `annotator.annotator` module API. [Annotator](https://github.com/byee4/annotator) · [JVarkit Biostar214299](https://lindenb.github.io/jvarkit/Biostar214299.html)

```bash
bin/tribe-stamp validate --config config/run.local.yaml
snakemake -n --cores 8 --use-conda --conda-frontend conda --conda-prefix work/conda \
  --configfile config/run.local.yaml
```

Omit `-n` when ready to run. SLURM users can use `bin/tribe-stamp run --config config/run.local.yaml --workdir "$PWD" --partition cpu`.

The first release marked STAR intermediate BAMs read-only. To regenerate those BAMs in an existing run directory, restore owner write permission for the specific files or choose a new `outdir`.

## Key outputs

The workflow writes results under `<outdir>/<group>/`. The bundled Drosophila example uses `work/results/tral-dm6-example/`. The paths below are relative to that run directory.

### Read QC and alignment

| Path | What to look for |
| --- | --- |
| `<sample>_result/after_qc/*_fastqc.html` | FastQC reports for the trimmed reads. The quick start creates these for `Tral-ADAR-1`. The default target also generates raw-read FastQC reports under `<sample>_result/before_qc/`. |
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

### Interpreting editing results

- **Site-level editing fraction** is the fraction of reads covering a genomic position that carry the edit. Read it alongside the coverage, confidence score, and matched-control signal. Low coverage or limited editor activity can leave an RBP target without a called site. Editor sequence and RNA structure preferences also affect which positions can be marked. [Xu et al., 2018](https://pubmed.ncbi.nlm.nih.gov/29127211/)
- **Gene-level ES and EPR** summarize editing across sites and samples. ES uses the count of reads carrying retained edits divided by the gene's filtered read count. EPR sums edited-read counts across retained sites before dividing by gene coverage, so a read spanning multiple edits can contribute more than once. Both metrics describe editing. Use expression counts separately to assess changes in RNA abundance.
- **Fisher workbook and volcano plot** compare edited and unedited read counts across each experimental-control replicate pair. For each gene, the workbook reports the largest pairwise Fisher P value and its Benjamini-Hochberg adjusted value (`padj`). The volcano plot shows the log2 fold change in mean ES on the x-axis, with 0.0001 added to each group's mean ES, and `-log10(padj)` on the y-axis. Positive fold changes mean stronger editing in the experimental group. Reproducible enrichment over the matched control supports an RNA as a candidate RBP target.
- **Metagene plots** show where called edits accumulate along annotated transcript regions. Use them to inspect patterns across samples, keeping annotation and coverage differences in mind.

For a worked example using a real gene and all four published samples, see [Read the published editing scores](example/hct116/#read-the-published-editing-scores).
