"""Collect sample-level read counts from the workflow's Cutadapt and STAR reports."""

import csv
from pathlib import Path


def cutadapt_total(path):
    with open(path, encoding="utf-8") as report:
        for line in report:
            key, _, count = line.partition(":")
            if key.strip() in {"Total read pairs processed", "Total reads processed"}:
                return int(count.strip().replace(",", ""))
    raise ValueError(f"Missing processed-read count in Cutadapt report {path}")


def star_counts(path):
    with open(path, encoding="utf-8") as report:
        metrics = {}
        for line in report:
            key, delimiter, value = line.partition("|")
            if delimiter:
                metrics[key.strip()] = value.strip()
    try:
        return (
            int(metrics["Number of input reads"]),
            int(metrics["Uniquely mapped reads number"]),
            metrics["Uniquely mapped reads %"],
        )
    except KeyError as error:
        raise ValueError(f"Missing STAR metric {error} in {path}") from error


def write_statistics(sample_ids, cutadapt_reports, star_reports, output):
    rows = [
        (sample, cutadapt_total(cutadapt), *star_counts(star))
        for sample, cutadapt, star in zip(sample_ids, cutadapt_reports, star_reports, strict=True)
    ]
    path = Path(output)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as table:
        writer = csv.writer(table, delimiter="\t", lineterminator="\n")
        writer.writerow(("", "total", "unfiltered_reads", "uniquely_mapped_reads", "uniquely_mapped_rate"))
        writer.writerows(rows)


if "snakemake" in globals():
    write_statistics(snakemake.params.sample_ids, snakemake.input.cutadapt, snakemake.input.star, snakemake.output[0])
