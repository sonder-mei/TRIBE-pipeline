#!/usr/bin/env python3
"""TRIBE-STAMP 1.2 usability wrapper.

Subcommands:
- validate: validate config and samples before running
- run: submit a controller Snakemake job (or run in foreground)
- resume: same as run, with optional unlock first
- unlock: run snakemake --unlock
- status: check latest controller job status
- failed: summarize failed-step err logs
"""

from __future__ import annotations

import argparse
import ast
import csv
import json
import os
import re
import shlex
import subprocess
import sys
from collections import deque
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Tuple


PROJECT_DIR = Path(__file__).resolve().parents[1]
SNAKEFILE = PROJECT_DIR / "Snakefile"
DEFAULT_CONDA_PREFIX = PROJECT_DIR / "work" / "conda"


REQUIRED_KEYS = [
    "outdir",
    "if_rmback",
    "data_tsv",
    "species",
    "group",
    "experimental_label",
    "control_label",
    "input_dir",
    "type",
    "threshold",
    "controlmerge",
    "if_star1",
    "rmsk",
    "gen_index",
    "adapt",
    "single_end",
    "strand_mode",
    "known_snp",
    "reference",
    "gtfdb",
    "annot",
    "regions",
    "intersect",
    "epkm",
    "confs",
    "gtf",
]


def as_bool(value: Any) -> bool:
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"1", "true", "yes", "y"}


def load_yaml(path: Path) -> Dict[str, Any]:
    try:
        import yaml  # type: ignore
    except Exception as exc:
        raise RuntimeError(
            "PyYAML is required. Install it in your Snakemake environment: pip install pyyaml"
        ) from exc

    with path.open("r", encoding="utf-8") as f:
        data = yaml.safe_load(f)

    if not isinstance(data, dict):
        raise ValueError(f"Config is not a YAML mapping: {path}")
    return data


def _read_samples_table(cfg: Dict[str, Any]) -> Tuple[List[Dict[str, str]], List[str]]:
    errors: List[str] = []
    data_tsv = Path(str(cfg.get("data_tsv", "")))
    sep = cfg.get("samples_sep", "|")
    rows: List[Dict[str, str]] = []

    if not data_tsv.exists():
        errors.append(f"data_tsv does not exist: {data_tsv}")
        return rows, errors

    with data_tsv.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter=sep)
        required_cols = {"sample", "knownline", "linefile", "linesnp"}
        if reader.fieldnames is None:
            errors.append(f"sample table has no header: {data_tsv}")
            return rows, errors

        missing_cols = sorted(required_cols.difference(reader.fieldnames))
        if missing_cols:
            errors.append(f"sample table missing columns {missing_cols}: {data_tsv}")
            return rows, errors

        for idx, row in enumerate(reader, start=2):
            sample_name = row.get("sample", "").strip()
            if not sample_name:
                errors.append(f"line {idx}: empty sample")
                continue
            if sample_name.startswith("#"):
                continue
            row["sample"] = sample_name
            rows.append(row)

    if not rows:
        errors.append(f"sample table has no data rows: {data_tsv}")
    return rows, errors


def validate_config(cfg_path: Path) -> Tuple[List[str], List[str], Dict[str, Any], List[str]]:
    errors: List[str] = []
    warnings: List[str] = []
    cfg = load_yaml(cfg_path)

    missing = [k for k in REQUIRED_KEYS if k not in cfg]
    if missing:
        errors.append(f"Missing required config keys: {missing}")

    ctype = str(cfg.get("type", ""))
    if ctype not in {"ag", "ct", "dual"}:
        errors.append("config.type must be one of: ag, ct, dual")

    strand_mode = str(cfg.get("strand_mode", ""))
    if strand_mode not in {"stranded", "unstranded"}:
        errors.append("config.strand_mode must be 'stranded' or 'unstranded'")

    confs = cfg.get("confs")
    if not isinstance(confs, list) or len(confs) == 0:
        errors.append("config.confs must be a non-empty list")

    adapt = cfg.get("adapt")
    if not isinstance(adapt, list) or len(adapt) < 2:
        errors.append("config.adapt must contain at least two adapter files")

    intersect_cfg = cfg.get("intersect", {})
    if not isinstance(intersect_cfg, dict):
        errors.append("config.intersect must be a mapping")
    elif as_bool(intersect_cfg.get("if", False)):
        samples = str(intersect_cfg.get("samples", "")).strip()
        if len([x for x in samples.split(",") if x.strip()]) < 2:
            errors.append("config.intersect.if=true requires at least two sample names in config.intersect.samples")

    epkm_cfg = cfg.get("epkm", {})
    if not isinstance(epkm_cfg, dict):
        errors.append("config.epkm must be a mapping")

    path_like_keys = [
        "data_tsv",
        "input_dir",
        "gen_index",
        "reference",
        "gtfdb",
        "annot",
        "regions",
        "gtf",
    ]
    for key in path_like_keys:
        val = cfg.get(key)
        if not val:
            errors.append(f"config.{key} is empty")
            continue
        p = Path(str(val))
        if not p.exists():
            errors.append(f"config.{key} path does not exist: {p}")

    if as_bool(cfg.get("if_star1", False)):
        p = Path(str(cfg.get("rmsk", "")))
        if not p.exists():
            errors.append(f"if_star1=true but config.rmsk path does not exist: {p}")

    for ap in cfg.get("adapt", []) if isinstance(cfg.get("adapt"), list) else []:
        p = Path(str(ap))
        if not p.exists():
            errors.append(f"adapter file does not exist: {p}")

    known_snp = cfg.get("known_snp", [])
    if isinstance(known_snp, list):
        expected = 2 if ctype == "dual" else 1
        if len(known_snp) < expected:
            errors.append(f"config.known_snp needs at least {expected} path(s) for type={ctype}")
        for snp in known_snp:
            p = Path(str(snp))
            if not p.exists():
                errors.append(f"known_snp file does not exist: {p}")
    else:
        errors.append("config.known_snp must be a list")

    samples, sample_errors = _read_samples_table(cfg)
    errors.extend(sample_errors)

    sample_names: List[str] = []
    if not sample_errors:
        input_dir = Path(str(cfg["input_dir"]))
        require_background_filter = as_bool(cfg.get("if_rmback", False))
        for row in samples:
            sample = row["sample"].strip()
            sample_names.append(sample)
            r1 = input_dir / f"{sample}_R1_001.fastq.gz"
            r2 = input_dir / f"{sample}_R2_001.fastq.gz"
            if not r1.exists() or not r2.exists():
                errors.append(f"sample fastq missing for '{sample}': {r1} / {r2}")

            # Keep validate behavior consistent with runtime:
            # when if_rmback=false, linefile/linesnp are optional and can stay empty.
            if not require_background_filter:
                continue

            knownline = as_bool(row.get("knownline", "false"))
            linefile = str(row.get("linefile", "")).strip()
            linesnp = str(row.get("linesnp", "")).strip()

            if not knownline:
                if not linefile:
                    errors.append(f"sample '{sample}': knownline=false but linefile is empty")
                else:
                    lr1 = input_dir / f"{linefile}_R1_001.fastq.gz"
                    lr2 = input_dir / f"{linefile}_R2_001.fastq.gz"
                    if not lr1.exists() or not lr2.exists():
                        warnings.append(
                            f"sample '{sample}': line background fastq not found ({lr1}, {lr2}); required if background SNP calling is used"
                        )
            else:
                if not linesnp:
                    errors.append(f"sample '{sample}': knownline=true but linesnp is empty")
                else:
                    try:
                        parsed = ast.literal_eval(linesnp)
                        if not isinstance(parsed, dict):
                            errors.append(f"sample '{sample}': linesnp must parse to a dict, got {type(parsed).__name__}")
                        else:
                            needed = ["ag", "ct"] if ctype == "dual" else [ctype]
                            for t in needed:
                                p = Path(str(parsed.get(t, "")))
                                if not p.exists():
                                    errors.append(f"sample '{sample}': linesnp['{t}'] missing or not found: {p}")
                    except Exception as exc:
                        errors.append(f"sample '{sample}': linesnp parse failed: {exc}")

    return errors, warnings, cfg, sample_names


def _build_snakemake_cmd(
    cfg_path: Path,
    cfg: Dict[str, Any],
    args: argparse.Namespace,
    log_dir: Path,
    workdir: Path,
) -> List[str]:
    conda_prefix = args.conda_prefix or str(DEFAULT_CONDA_PREFIX)

    cluster_cmd = (
        f"sbatch --partition={args.partition} -N 1 --job-name={{rule}} "
        f"--output={log_dir}/%j.{{rule}}.out --error={log_dir}/%j.{{rule}}.err "
        f"--cpus-per-task={{threads}}"
    )

    cmd = [
        "snakemake",
        "-s",
        str(SNAKEFILE),
        "--directory",
        str(workdir),
        "--configfile",
        str(cfg_path),
        "--latency-wait",
        str(args.latency_wait),
        "--jobs",
        str(args.jobs),
        "--cluster",
        cluster_cmd,
        "--printshellcmds",
        "--show-failed-logs",
    ]

    if args.use_conda:
        cmd.extend(["--use-conda", "--conda-frontend", args.conda_frontend, "--conda-prefix", conda_prefix])
    if args.rerun_incomplete:
        cmd.append("--rerun-incomplete")
    if args.keep_going:
        cmd.append("--keep-going")
    if args.quiet:
        cmd.append("--quiet")
    if args.dry_run:
        cmd.append("-n")

    return cmd


def _resolve_workdir(args: argparse.Namespace, cfg_path: Path, cfg: Dict[str, Any] | None = None) -> Path:
    # Priority: CLI --workdir > config.workdir > directory of --config file
    cli_workdir = getattr(args, "workdir", None)
    if cli_workdir:
        return Path(cli_workdir).resolve()

    if cfg is not None:
        cfg_workdir = cfg.get("workdir")
        if cfg_workdir:
            return Path(str(cfg_workdir)).resolve()

    return cfg_path.resolve().parent


def _write_run_meta(log_dir: Path, payload: Dict[str, Any]) -> None:
    path = log_dir / "tribe_last_run.json"
    with path.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, ensure_ascii=False)


def _run_local(cmd: List[str]) -> int:
    print("[INFO] Running Snakemake in foreground:")
    print("       " + shlex.join(cmd))
    return subprocess.call(cmd)


def _submit_controller(cmd: List[str], cfg: Dict[str, Any], args: argparse.Namespace, log_dir: Path) -> int:
    controller_partition = args.controller_partition or args.partition
    job_name = f"tribe_ctrl_{cfg['group']}"

    wrap = f"cd {shlex.quote(str(PROJECT_DIR))} && {shlex.join(cmd)}"
    sbatch_cmd = [
        "sbatch",
        "--parsable",
        "--partition",
        controller_partition,
        "-N",
        "1",
        "--cpus-per-task",
        str(args.controller_cpus),
        "--job-name",
        job_name,
        "--output",
        str(log_dir / "controller.%j.out"),
        "--error",
        str(log_dir / "controller.%j.err"),
        "--wrap",
        wrap,
    ]

    print("[INFO] Submitting controller job:")
    print("       " + shlex.join(sbatch_cmd))

    proc = subprocess.run(sbatch_cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        print(proc.stderr.strip(), file=sys.stderr)
        return proc.returncode

    job_id = proc.stdout.strip().split(";")[0]
    print(f"[OK] Controller job submitted: {job_id}")
    print(f"[INFO] Controller logs: {log_dir}/controller.<jobid>.out|err")
    print(f"[INFO] Rule logs: {log_dir}/<slurm_jobid>.<rule>.out|err")

    _write_run_meta(
        log_dir,
        {
            "timestamp": datetime.now().isoformat(timespec="seconds"),
            "config": str(args.config),
            "group": cfg["group"],
            "outdir": cfg["outdir"],
            "controller_job_id": job_id,
            "controller_partition": controller_partition,
            "partition": args.partition,
            "snakemake_cmd": cmd,
        },
    )
    return 0


def cmd_validate(args: argparse.Namespace) -> int:
    errors, warnings, cfg, samples = validate_config(args.config)

    print(f"[INFO] config: {args.config}")
    print(f"[INFO] group: {cfg.get('group', '<missing>')}")
    print(f"[INFO] samples detected: {len(samples)}")

    for w in warnings:
        print(f"[WARN] {w}")

    if errors:
        for e in errors:
            print(f"[ERROR] {e}")
        return 2

    print("[OK] validation passed")
    return 0


def _prepare_run(args: argparse.Namespace) -> Tuple[int, Dict[str, Any], Path, List[str]]:
    errors, warnings, cfg, _ = validate_config(args.config)
    for w in warnings:
        print(f"[WARN] {w}")
    if errors:
        for e in errors:
            print(f"[ERROR] {e}")
        return 2, {}, Path("."), []

    outdir = Path(str(cfg["outdir"]))
    group = str(cfg["group"])
    log_dir = outdir / group / "log"
    log_dir.mkdir(parents=True, exist_ok=True)
    workdir = _resolve_workdir(args, args.config, cfg)
    workdir.mkdir(parents=True, exist_ok=True)
    args.workdir = workdir

    cmd = _build_snakemake_cmd(args.config, cfg, args, log_dir, workdir)
    return 0, cfg, log_dir, cmd


def cmd_run(args: argparse.Namespace) -> int:
    code, cfg, log_dir, cmd = _prepare_run(args)
    if code != 0:
        return code

    if args.foreground:
        return _run_local(cmd)
    return _submit_controller(cmd, cfg, args, log_dir)


def cmd_unlock(args: argparse.Namespace) -> int:
    cfg = load_yaml(args.config)
    workdir = _resolve_workdir(args, args.config, cfg)
    workdir.mkdir(parents=True, exist_ok=True)
    cmd = [
        "snakemake",
        "-s",
        str(SNAKEFILE),
        "--directory",
        str(workdir),
        "--configfile",
        str(args.config),
        "--unlock",
    ]
    print("[INFO] Unlock command:")
    print("       " + shlex.join(cmd))
    outdir = Path(str(cfg["outdir"]))
    group = str(cfg["group"])
    (outdir / group / "log").mkdir(parents=True, exist_ok=True)
    return subprocess.call(cmd)


def cmd_resume(args: argparse.Namespace) -> int:
    if args.unlock_first:
        code = cmd_unlock(args)
        if code != 0:
            return code
    return cmd_run(args)


def _load_latest_meta(cfg: Dict[str, Any]) -> Dict[str, Any] | None:
    path = Path(str(cfg["outdir"])) / str(cfg["group"]) / "log" / "tribe_last_run.json"
    if not path.exists():
        return None
    with path.open("r", encoding="utf-8") as f:
        return json.load(f)


def cmd_status(args: argparse.Namespace) -> int:
    cfg = load_yaml(args.config)
    job_id = args.job_id
    if not job_id:
        meta = _load_latest_meta(cfg)
        if meta:
            job_id = str(meta.get("controller_job_id", ""))
    if not job_id:
        print("[ERROR] no job id provided and no tribe_last_run.json found", file=sys.stderr)
        return 2

    print(f"[INFO] checking job: {job_id}")

    sq = subprocess.run(["squeue", "-j", str(job_id)], capture_output=True, text=True)
    if sq.returncode == 0 and sq.stdout.strip():
        print(sq.stdout.rstrip())
        return 0

    sa = subprocess.run(["sacct", "-j", str(job_id), "--format=JobID,JobName,State,ExitCode"], capture_output=True, text=True)
    if sa.returncode == 0:
        print(sa.stdout.rstrip())
        return 0

    print("[ERROR] failed to query job status by squeue/sacct", file=sys.stderr)
    return 1


def _tail_lines(path: Path, lines: int) -> List[str]:
    dq: deque[str] = deque(maxlen=lines)
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            dq.append(line.rstrip("\n"))
    return list(dq)


_FAIL_PATTERNS = [
    re.compile(r"error in rule", re.IGNORECASE),
    re.compile(r"ruleexception", re.IGNORECASE),
    re.compile(r"workflowerror", re.IGNORECASE),
    re.compile(r"missinginputexception", re.IGNORECASE),
    re.compile(r"missingoutputexception", re.IGNORECASE),
    re.compile(r"inputfunctionexception", re.IGNORECASE),
    re.compile(r"clusterjobexception", re.IGNORECASE),
    re.compile(r"traceback \(most recent call last\):", re.IGNORECASE),
    re.compile(r"exiting because a job execution failed", re.IGNORECASE),
    re.compile(r"one or more jobs did not complete successfully", re.IGNORECASE),
    re.compile(r"command exited with non-zero exit code", re.IGNORECASE),
    re.compile(r"non-zero exit status", re.IGNORECASE),
    re.compile(r"calledprocesserror", re.IGNORECASE),
    re.compile(r"segmentation fault", re.IGNORECASE),
    re.compile(r"permission denied", re.IGNORECASE),
    re.compile(r"command not found", re.IGNORECASE),
    re.compile(r"no such file or directory", re.IGNORECASE),
    re.compile(r"^\s*(error|fatal)\s*[:\]]", re.IGNORECASE),
    re.compile(r"slurmstepd: error:", re.IGNORECASE),
]


def _failure_markers(path: Path, max_hits: int = 6) -> List[str]:
    hits: List[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for raw in f:
            line = raw.rstrip("\n")
            if not line.strip():
                continue
            for pat in _FAIL_PATTERNS:
                if pat.search(line):
                    hits.append(line.strip())
                    break
            if len(hits) >= max_hits:
                break
    return hits


def _latest_run_err_files(log_dir: Path, cfg: Dict[str, Any], err_files: List[Path], only_latest: bool) -> Tuple[List[Path], Dict[str, Any] | None]:
    if not only_latest:
        return err_files, None

    meta = _load_latest_meta(cfg)
    if not meta:
        return err_files, None

    timestamp = str(meta.get("timestamp", "")).strip()
    controller_job_id = str(meta.get("controller_job_id", "")).strip()
    try:
        run_start = datetime.fromisoformat(timestamp).timestamp()
    except Exception:
        return err_files, meta

    # allow slight clock/file timestamp drift around controller submission time
    cutoff = run_start - 120
    picked: List[Path] = []
    controller_err = log_dir / f"controller.{controller_job_id}.err" if controller_job_id else None
    for path in err_files:
        if controller_err and path == controller_err:
            picked.append(path)
            continue
        if path.stat().st_mtime >= cutoff:
            picked.append(path)
    return picked, meta


def cmd_failed(args: argparse.Namespace) -> int:
    errors, warnings, cfg, sample_names = validate_config(args.config)
    for w in warnings:
        print(f"[WARN] {w}")
    if errors:
        for e in errors:
            print(f"[ERROR] {e}")
        return 2

    log_dir = Path(str(cfg["outdir"])) / str(cfg["group"]) / "log"
    if not log_dir.exists():
        print(f"[ERROR] log directory does not exist: {log_dir}")
        return 2

    err_files = sorted([p for p in log_dir.glob("*.err") if p.stat().st_size > 0], key=lambda p: p.stat().st_mtime, reverse=True)
    if not err_files:
        print(f"[OK] no non-empty err files found in {log_dir}")
        return 0

    err_files, run_meta = _latest_run_err_files(log_dir, cfg, err_files, args.latest_only)
    if args.latest_only:
        if run_meta:
            run_ts = str(run_meta.get("timestamp", "<unknown>"))
            run_id = str(run_meta.get("controller_job_id", "<unknown>"))
            print(f"[INFO] latest run scope: controller_job_id={run_id}, timestamp={run_ts}")
        else:
            print("[WARN] tribe_last_run.json missing/invalid; falling back to scanning all err files")

    if not err_files:
        print("[OK] no non-empty err files in latest run scope")
        return 0

    failed_entries: List[Tuple[Path, List[str]]] = []
    for path in err_files:
        markers = _failure_markers(path)
        if markers:
            failed_entries.append((path, markers))

    if not failed_entries:
        print(f"[OK] scanned {len(err_files)} non-empty err file(s), no failed steps detected")
        return 0

    print(f"[INFO] failed err files detected: {len(failed_entries)} (scanned {len(err_files)} non-empty err files)")
    count = 0
    for path, markers in failed_entries:
        if count >= args.top:
            break
        count += 1

        name = path.name
        rule_guess = "unknown"
        parts = name.split(".")
        if len(parts) >= 3:
            rule_guess = parts[1]

        last_lines = _tail_lines(path, args.lines)
        joined = "\n".join(last_lines)
        hit_samples = [s for s in sample_names if s in joined]

        print("=" * 80)
        print(f"file: {path}")
        print(f"size: {path.stat().st_size} bytes")
        print(f"mtime: {datetime.fromtimestamp(path.stat().st_mtime).isoformat(timespec='seconds')}")
        print(f"rule: {rule_guess}")
        if hit_samples:
            print(f"sample_hint: {', '.join(hit_samples[:6])}")
        print("failure_markers:")
        for line in markers[:3]:
            print(f"  {line}")
        print("last_lines:")
        for line in last_lines:
            print(f"  {line}")

    if len(failed_entries) > args.top:
        print("=" * 80)
        print(f"[INFO] showing {args.top}/{len(failed_entries)} failed files; use --top to view more")

    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="TRIBE-STAMP 1.2 workflow utility")
    sub = parser.add_subparsers(dest="command", required=True)

    p_validate = sub.add_parser("validate", help="validate config and sample table")
    p_validate.add_argument("--config", required=True, type=Path)
    p_validate.set_defaults(func=cmd_validate)

    def add_run_args(p: argparse.ArgumentParser) -> None:
        p.add_argument("--config", required=True, type=Path)
        p.add_argument("--workdir", type=Path, default=None, help="Snakemake working directory (default: directory containing --config)")
        p.add_argument("--jobs", type=int, default=100)
        p.add_argument("--partition", default="cpu")
        p.add_argument("--controller-partition", default=None)
        p.add_argument("--controller-cpus", type=int, default=2)
        p.add_argument("--latency-wait", type=int, default=180)
        p.add_argument("--use-conda", action="store_true", default=True)
        p.add_argument("--conda-frontend", choices=("conda", "mamba"), default="conda")
        p.add_argument("--conda-prefix", default=None)
        p.add_argument("--foreground", action="store_true", help="run in foreground instead of submitting a controller sbatch job")
        p.add_argument("--dry-run", action="store_true")
        p.add_argument("--rerun-incomplete", action="store_true", default=True)
        p.add_argument("--keep-going", action="store_true", default=True)
        p.add_argument("--quiet", action="store_true", default=False)

    p_run = sub.add_parser("run", help="validate then start workflow")
    add_run_args(p_run)
    p_run.set_defaults(func=cmd_run)

    p_resume = sub.add_parser("resume", help="resume workflow (optionally unlock first)")
    add_run_args(p_resume)
    p_resume.add_argument("--unlock-first", action="store_true")
    p_resume.set_defaults(func=cmd_resume)

    p_unlock = sub.add_parser("unlock", help="run snakemake --unlock")
    p_unlock.add_argument("--config", required=True, type=Path)
    p_unlock.add_argument("--workdir", type=Path, default=None, help="Snakemake working directory (default: directory containing --config)")
    p_unlock.set_defaults(func=cmd_unlock)

    p_status = sub.add_parser("status", help="show status of controller job")
    p_status.add_argument("--config", required=True, type=Path)
    p_status.add_argument("--job-id", default=None)
    p_status.set_defaults(func=cmd_status)

    p_failed = sub.add_parser("failed", help="summarize failed-step err logs only (latest run by default,use \"--all-runs\" to scan all historical errors)")
    p_failed.add_argument("--config", required=True, type=Path)
    p_failed.add_argument("--top", type=int, default=10)
    p_failed.add_argument("--lines", type=int, default=25)
    p_failed.add_argument("--latest-only", action="store_true", default=True, help="only scan err files from latest run metadata")
    p_failed.add_argument("--all-runs", action="store_false", dest="latest_only", help="scan all historical err files")
    p_failed.set_defaults(func=cmd_failed)

    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    if args.config and not args.config.exists():
        print(f"[ERROR] config file does not exist: {args.config}", file=sys.stderr)
        return 2

    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
