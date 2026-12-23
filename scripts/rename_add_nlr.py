#!/usr/bin/env python3
"""Rename Helixer-add NLR genes before final merging.

New names follow <chromosome>add<number>NLR, e.g. Chr5add1NLR.
Numbering restarts on each chromosome and follows genomic coordinate order.
"""

import argparse
import re
from pathlib import Path


ID_RE = re.compile(r"(?:^|;)ID=([^;]+)")


def gene_id(attributes):
    match = ID_RE.search(attributes)
    return match.group(1) if match else None


def chromosome_order(chromosome):
    match = re.search(r"(\d+)", chromosome)
    if match:
        return (0, int(match.group(1)), chromosome)
    return (1, 0, chromosome)


def safe_name(text):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", text)


def replace_ids(text, mapping):
    for old_id in sorted(mapping, key=len, reverse=True):
        text = text.replace(old_id, mapping[old_id])
    return text


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gff", required=True, help="add-only NLR GFF")
    parser.add_argument("--map-out", required=True, help="old-to-new ID map")
    parser.add_argument(
        "--replace",
        nargs="*",
        default=[],
        help="files or directories whose text content should be updated",
    )
    parser.add_argument("--suffix", default="add")
    parser.add_argument("--nlr-suffix", default="NLR")
    args = parser.parse_args()

    gff_path = Path(args.gff)
    lines = gff_path.read_text().splitlines(keepends=True)

    genes = {}
    for line in lines:
        if line.startswith("#"):
            continue
        columns = line.rstrip("\n").split("\t")
        if len(columns) < 9 or columns[2] != "gene":
            continue
        old_id = gene_id(columns[8])
        if old_id:
            genes[old_id] = (columns[0], int(columns[3]))

    ordered = sorted(
        ((chrom, start, old_id) for old_id, (chrom, start) in genes.items()),
        key=lambda item: (chromosome_order(item[0]), item[1], item[2]),
    )

    counters = {}
    mapping = {}
    for chromosome, _start, old_id in ordered:
        chromosome_name = safe_name(chromosome)
        counters[chromosome_name] = counters.get(chromosome_name, 0) + 1
        mapping[old_id] = (
            f"{chromosome_name}{args.suffix}"
            f"{counters[chromosome_name]}{args.nlr_suffix}"
        )

    if mapping:
        gff_path.write_text(replace_ids("".join(lines), mapping))

    map_path = Path(args.map_out)
    map_path.parent.mkdir(parents=True, exist_ok=True)
    with map_path.open("w") as handle:
        for chromosome, _start, old_id in ordered:
            handle.write(f"{old_id}\t{mapping[old_id]}\n")

    for target in args.replace:
        target_path = Path(target)
        if target_path.is_dir():
            files = [path for path in target_path.rglob("*") if path.is_file()]
        elif target_path.is_file():
            files = [target_path]
        else:
            continue
        for path in files:
            try:
                original = path.read_text()
            except UnicodeDecodeError:
                continue
            if not any(old_id in original for old_id in mapping):
                continue
            path.write_text(replace_ids(original, mapping))

    print(f"Renamed {len(mapping)} add NLR gene(s)")
    for chromosome, _start, old_id in ordered:
        print(f"  {old_id}\t{mapping[old_id]}")


if __name__ == "__main__":
    main()
