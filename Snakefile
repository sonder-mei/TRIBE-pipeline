import os
import re
import ast
import pandas as pd

shell: '/bin/bash -e'

PROJECT_DIR = os.path.dirname(workflow.snakefile)
config.setdefault("project_dir", PROJECT_DIR)
config["project_dir"] = os.path.abspath(config["project_dir"])
config.setdefault("envs_dir", os.path.join(config["project_dir"], "envs"))
config["envs_dir"] = os.path.abspath(config["envs_dir"])
config.setdefault("annotator_dir", os.path.join(PROJECT_DIR, "external", "annotator"))
config.setdefault("biostar_jar", os.path.join(PROJECT_DIR, "external", "biostar214299.jar"))
SCRIPT_DIR = os.path.join(config["project_dir"], "script")
config.setdefault("samples_sep", "|")


def as_bool(value):
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"1", "true", "yes", "y"}


required_keys = [
    "outdir", "if_rmback", "data_tsv", "species", "group", "experimental_label",
    "control_label", "input_dir", "type", "threshold", "controlmerge", "if_star1",
    "rmsk", "gen_index", "adapt", "single_end", "strand_mode", "known_snp",
    "reference", "gtfdb", "annot", "regions", "intersect", "epkm", "confs",
    "gtf"
]
missing_keys = [k for k in required_keys if k not in config]
if missing_keys:
    raise ValueError(f"Missing required config keys: {missing_keys}")

if config["type"] not in {"ag", "ct", "dual"}:
    raise ValueError("config.type must be one of: ag, ct, dual")
if config["strand_mode"] not in {"stranded", "unstranded"}:
    raise ValueError("config.strand_mode must be 'stranded' or 'unstranded'")
if not isinstance(config["confs"], list) or len(config["confs"]) == 0:
    raise ValueError("config.confs must be a non-empty list")
if not isinstance(config["adapt"], list) or len(config["adapt"]) < 2:
    raise ValueError("config.adapt must contain at least two adapter files")

num = 20
qual = "20"
thread = 12
input_dir = config['input_dir']

samples = pd.read_csv(config['data_tsv'], header=0, sep=config.get("samples_sep", "|")).set_index("sample", drop=False)
if samples.empty:
    raise ValueError("Sample table is empty: config.data_tsv")
for col in ["sample", "knownline", "linefile", "linesnp"]:
    if col not in samples.columns:
        raise ValueError(f"Missing required column '{col}' in sample table")

os.makedirs(f"{config['outdir']}/{config['group']}/log/", exist_ok=True)

IF_RMBACK = as_bool(config["if_rmback"])
IF_STAR1 = as_bool(config["if_star1"])
INTERSECT_ENABLED = as_bool(config["intersect"]["if"])
EPKM_ENABLED = as_bool(config["epkm"]["if"])

wildcard_constraints:
    groupid=config['group'],
    id="|".join(samples["sample"]),
    outdir=config['outdir'],
    strand="rev|fwd",
    species=config['species'],
    conf=r"\d+(\.\d+)",
    genetype="coding|noncoding",
    sampletype="ag|ct"


def common_prefix(file_names):
    if not file_names:
        return ""
    file_names.sort()
    first_file = file_names[0]
    last_file = file_names[-1]
    for i, c in enumerate(first_file):
        if c != last_file[i]:
            return first_file[:i]
    return first_file


def get_line(wildcards, sample_type):
    local_samples = pd.read_csv(config['data_tsv'], header=0, sep=config.get("samples_sep", "|")).set_index("sample", drop=False)

    def parse_linesnp(x):
        if pd.isnull(x):
            return {}
        if isinstance(x, dict):
            return x
        try:
            return ast.literal_eval(x)
        except Exception:
            return {}

    local_samples['linesnp'] = local_samples['linesnp'].apply(parse_linesnp)
    if as_bool(local_samples.loc[wildcards.id, "knownline"]):
        line_map = local_samples.loc[wildcards.id, "linesnp"]
        if sample_type not in line_map:
            raise ValueError(f"Sample {wildcards.id} knownline=true but linesnp missing '{sample_type}' entry")
        return line_map[sample_type]

    linefile = local_samples.loc[wildcards.id, "linefile"]
    return "{outdir}/{groupid}/line_snp/snp_calling/{linefile}_from_{id}.varfilter.{sample_type}.filter.bed".format(
        linefile=linefile, sample_type=sample_type, **wildcards
    )


def get_linefile(wildcards):
    line = samples.loc[wildcards.id, "linefile"]
    return expand("{input_dir}/{line}_{R}_001.fastq.gz", input_dir=config['input_dir'], R=["R1", "R2"], line=line)


def get_im(wildcards, sample_type):
    if IF_RMBACK:
        return "{outdir}/{groupid}/{id}_result/{sampletype}/snp_removal/{id}_STAR.im.annotated.{controlmerge}_del.bed".format(
            sampletype=sample_type, **wildcards
        )
    return "{outdir}/{groupid}/{id}_result/{sampletype}/im_path/{id}_STAR.im.annotated".format(
        sampletype=sample_type, **wildcards
    )


def get_input_star(wildcards):
    if IF_STAR1:
        return expand("{outdir}/{groupid}/{id}_result/rmrep_dir/{id}_STAR_Unmapped.out.{{mate}}".format(**wildcards), mate=["mate1", "mate2"])
    return expand("{outdir}/{groupid}/{id}_result/cutadapt_path/{id}_trimmed_{{R}}.fastq".format(**wildcards), R=["R1", "R2"])


def get_star2(wildcards):
    if IF_STAR1:
        return expand("{outdir}/{groupid}/line_snp/{id}/{line}_STAR_Unmapped.out.{{mate}}".format(**wildcards), mate=["mate1", "mate2"])
    return expand("{outdir}/{groupid}/line_snp/{id}/{line}_trimmed_{{R}}.fastq".format(**wildcards), R=["R1", "R2"])


RULES_DIR = os.path.join(config["project_dir"], "rules")
include: os.path.join(RULES_DIR, "common")
# include: os.path.join(RULES_DIR, "call_linesnp")

if config['type'] == "ag":
    types = ["ag"]
    include: os.path.join(RULES_DIR, "call_ag")
elif config['type'] == "ct":
    types = ["ct"]
    include: os.path.join(RULES_DIR, "call_ct")
else:
    types = ["ag", "ct"]
    include: os.path.join(RULES_DIR, "call_ag")
    include: os.path.join(RULES_DIR, "call_ct")

if INTERSECT_ENABLED:
    inters = [x for x in config['intersect']['samples'].split(',') if x.strip()]
    if len(inters) < 2:
        raise ValueError("config.intersect.if=true requires at least two sample names in config.intersect.samples")

    commonpart = common_prefix(inters)
    sample_con = ' '.join(inters)
    new = re.findall(rf"{commonpart}(.+?)\b", sample_con)
    names = '_'.join(new)


def get_final_output():
    genetypes = ["coding", "noncoding"]
    species = config['species']
    outdir = config['outdir']
    groupid = config['group']
    controlmerge = config['controlmerge']
    final_output = []

    final_output.append(f"{outdir}/{groupid}/counts_path/{groupid}.mapreads.counts.g_genename.txt")
    window_utr3_st_before = config['epkm']['windows']['window_utr3_st_before']
    window_utr3_st_after = config['epkm']['windows']['window_utr3_st_after']

    for sampletype in types:
        final_output.extend(
            f"{outdir}/{groupid}/{sampletype}/metaplot_conffilter/{groupid}_metagene_conf{conf}_{species}_genes.rep1.pdf"
            for conf in config['confs']
        )
        final_output.append(f"{outdir}/{groupid}/{sampletype}/counts_path/{groupid}.merged.sorted.rmdup.readfiltered.sorted.reads.counts.g_genename.txt")
        final_output.append(f"{outdir}/{groupid}/counts_path/statistics.txt")

        for genetype in genetypes:
            final_output.extend(
                f"{outdir}/{groupid}/{sampletype}/{genetype}/counts_path/{groupid}_edits{controlmerge}_conf{conf}_{genetype}_geneuniq_freLESS095_cover10.mer.readfiltered.countgname.txt"
                for conf in config['confs']
            )
            final_output.extend(
                f"{outdir}/{groupid}/{sampletype}/{genetype}/downstream/{groupid}conf{conf}_{genetype}_edit.reads.div.reads_in_genename_computing_tpm1any_edits1any1.csv"
                for conf in config['confs']
            )
            final_output.extend(
                f"{outdir}/{groupid}/{sampletype}/{genetype}/downstream/{groupid}_conf{conf}_epr.coverage_tpm0.0001.csv"
                for conf in config['confs']
            )

        if INTERSECT_ENABLED:
            final_output.append(f"{outdir}/{groupid}/{sampletype}/intersect/{commonpart}_{names}.csv")

    for sid in samples.loc[:, 'sample']:
        final_output.append(f"{outdir}/{groupid}/{sid}_result/before_qc")
        final_output.append(f"{outdir}/{groupid}/{sid}_result/after_qc/")

        if IF_STAR1:
            final_output.append(f"{outdir}/{groupid}/{sid}_result/rmrep_dir/fastqc/")

        for sampletype in types:
            final_output.append(f"{outdir}/{groupid}/{sid}_result/{sampletype}/im_path/{sid}_STAR_Aligned.out.bed")
            if EPKM_ENABLED:
                final_output.append(
                    f"{outdir}/{groupid}/{sampletype}/coding/epkm/{sid}_edits_ctrlSNPdel_cv{conf}_editsfilter_utr3_st.winbefore{window_utr3_st_before}.after{window_utr3_st_after}_epkmeditssum.csv"
                    for conf in config['confs']
                )
            for genetype in genetypes:
                final_output.extend(
                    f"{outdir}/{groupid}/{sid}_result/{sampletype}/{genetype}/edits_filter_out/{sid}_edits_{controlmerge}.del_conf{conf}_{genetype}_genenameuniq_freLESS095_coverage10.csv"
                    for conf in config['confs']
                )
                final_output.extend(
                    f"{outdir}/{groupid}/{sid}_result/{sampletype}/{genetype}/read_covervariant_dir/{sid}.merged.sorted.rmdup.readfiltered_cover_edits.{controlmerge}.del_conf{conf}_{genetype}.fre095cov10"
                    for conf in config['confs']
                )

    flattened = []
    for item in final_output:
        if isinstance(item, str):
            flattened.append(item)
        else:
            flattened.extend(list(item))
    return flattened


rule all:
    input:
        get_final_output()
