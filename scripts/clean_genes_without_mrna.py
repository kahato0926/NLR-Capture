#!/usr/bin/env python3
"""Remove GFF3 genes without an mRNA/transcript and their feature branches.

Usage: python scripts/clean_genes_without_mrna.py -i input.gff -o cleaned.gff
"""

import argparse
import gzip
import sys
from pathlib import Path


TRANSCRIPT_TYPES = {"mRNA", "transcript"}


def parse_feature(line, line_number):
    fields = line.rstrip("\r\n").split("\t")
    if len(fields) != 9:
        raise ValueError(f"line {line_number}: expected 9 GFF columns, found {len(fields)}")

    identifier = None
    parents = []
    for attribute in fields[8].split(";"):
        key, separator, value = attribute.partition("=")
        if not separator:
            continue
        if key == "ID":
            identifier = value
        elif key == "Parent":
            parents.extend(parent for parent in value.split(",") if parent)

    if fields[2] == "gene" and not identifier:
        raise ValueError(f"line {line_number}: gene feature is missing an ID attribute")

    return {
        "line_number": line_number,
        "line": line,
        "fields": fields,
        "feature_type": fields[2],
        "identifier": identifier,
        "parents": parents,
    }


def clean_gff_lines(lines, remove_orphan_parents=False):
    lines = list(lines)
    features = {}
    identifiers = set()
    mrna_parents = set()
    in_fasta = False

    for line_number, line in enumerate(lines, start=1):
        if line.startswith("##FASTA"):
            in_fasta = True
        if in_fasta or line.startswith("#") or not line.strip():
            continue

        feature = parse_feature(line, line_number)
        features[line_number - 1] = feature
        if feature["identifier"]:
            identifiers.add(feature["identifier"])
        if feature["feature_type"] in TRANSCRIPT_TYPES:
            mrna_parents.update(feature["parents"])

    genes_without_mrna = {
        feature["identifier"]
        for feature in features.values()
        if feature["feature_type"] == "gene"
        and feature["identifier"] not in mrna_parents
    }
    removed_lines = {
        index
        for index, feature in features.items()
        if feature["feature_type"] == "gene"
        and feature["identifier"] in genes_without_mrna
    }
    removed_ids = set(genes_without_mrna)

    if remove_orphan_parents:
        for feature in features.values():
            removed_ids.update(
                parent for parent in feature["parents"] if parent not in identifiers
            )

    # Some GFFs omit transcript records but leave exon Parent IDs such as gene.1.
    # Treat those missing transcript IDs as part of the corresponding gene branch.
    for feature in features.values():
        for parent in feature["parents"]:
            if parent in identifiers:
                continue
            if any(parent.startswith(f"{gene_id}.") for gene_id in genes_without_mrna):
                removed_ids.add(parent)

    changed = True
    while changed:
        changed = False
        for index, feature in features.items():
            if index in removed_lines:
                continue
            if feature["identifier"] in removed_ids:
                removed_lines.add(index)
                changed = True
            elif feature["parents"] and all(
                parent in removed_ids for parent in feature["parents"]
            ):
                removed_lines.add(index)
                if feature["identifier"]:
                    removed_ids.add(feature["identifier"])
                changed = True

    cleaned = []
    for index, line in enumerate(lines):
        feature = features.get(index)
        if feature is None or index in removed_lines:
            if index not in removed_lines:
                cleaned.append(line)
            continue

        removed_parents = [
            parent for parent in feature["parents"] if parent in removed_ids
        ]
        if not removed_parents:
            cleaned.append(line)
            continue

        fields = feature["fields"]
        attributes = fields[8].split(";")
        for attribute_index, attribute in enumerate(attributes):
            key, separator, value = attribute.partition("=")
            if key == "Parent" and separator:
                remaining = [
                    parent for parent in value.split(",")
                    if parent and parent not in removed_ids
                ]
                attributes[attribute_index] = f"Parent={','.join(remaining)}"
                break
        fields[8] = ";".join(attributes)
        newline = "\r\n" if line.endswith("\r\n") else "\n" if line.endswith("\n") else ""
        cleaned.append("\t".join(fields) + newline)

    removed_gene_count = sum(
        1 for index in removed_lines
        if features[index]["feature_type"] == "gene"
    )
    return cleaned, {
        "removed_genes": removed_gene_count,
        "removed_features": len(removed_lines),
    }


def read_gff(path):
    with path.open("rb") as stream:
        compressed = stream.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        return stream.readlines()


def write_gff(path, lines):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="utf-8", newline="") as stream:
        stream.writelines(lines)


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Remove gene features without an mRNA/transcript and their child "
            "features from a GFF3 file. Writes to a separate output file."
        )
    )
    parser.add_argument("-i", "--input", required=True, type=Path, help="input GFF3")
    parser.add_argument("-o", "--output", required=True, type=Path, help="output GFF3")
    parser.add_argument(
        "--remove-orphan-parents",
        action="store_true",
        help="also remove features whose Parent IDs are absent from the GFF",
    )
    args = parser.parse_args()

    try:
        input_path = args.input.resolve()
        output_path = args.output.resolve()
        if input_path == output_path:
            parser.error("input and output must be different files")
        cleaned, summary = clean_gff_lines(
            read_gff(input_path),
            remove_orphan_parents=args.remove_orphan_parents,
        )
        output_path.parent.mkdir(parents=True, exist_ok=True)
        write_gff(output_path, cleaned)
    except (OSError, UnicodeError, ValueError, gzip.BadGzipFile) as error:
        parser.exit(1, f"error: {error}\n")

    print(
        f"Removed {summary['removed_genes']} genes and "
        f"{summary['removed_features']} total features; wrote {output_path}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
