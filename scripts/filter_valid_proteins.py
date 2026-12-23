#!/usr/bin/env python3
"""Keep proteins that start with M and contain only standard amino acids."""

import argparse
import sys
from pathlib import Path


VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")


def read_records(path):
    records = []
    header = None
    sequence = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(sequence)))
                header = line
                sequence = []
            elif line:
                sequence.append(line.strip())
    if header is not None:
        records.append((header, "".join(sequence)))
    return records


def protein_id(header):
    return header[1:].split()[0] if len(header) > 1 else ""


def write_fasta(path, records):
    with path.open("w", encoding="utf-8") as handle:
        for header, sequence in records:
            handle.write(header + "\n")
            for start in range(0, len(sequence), 60):
                handle.write(sequence[start:start + 60] + "\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", required=True, type=Path)
    parser.add_argument("-o", "--output", required=True, type=Path)
    parser.add_argument("-e", "--excluded", type=Path)
    args = parser.parse_args()

    records = read_records(args.input)
    kept = []
    excluded = []

    for header, sequence in records:
        seq = sequence.upper()
        pid = protein_id(header)
        reason = ""
        if not seq:
            reason = "empty"
        elif seq[0] != "M":
            reason = "not_M_start"
        else:
            invalid = sorted(set(seq) - VALID_AA)
            if invalid:
                reason = "invalid_chars:" + ",".join(invalid)
        if reason:
            excluded.append((pid, reason, seq[:1], "".join(sorted(set(seq) - VALID_AA))))
        else:
            kept.append((header, seq))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_fasta(args.output, kept)
    if args.excluded:
        args.excluded.parent.mkdir(parents=True, exist_ok=True)
        with args.excluded.open("w", encoding="utf-8") as handle:
            handle.write("protein_id\treason\tfirst_aa\tinvalid_chars\n")
            for row in excluded:
                handle.write("\t".join(row) + "\n")

    print(
        "filter_valid_proteins: total={} kept={} excluded={}".format(
            len(records), len(kept), len(excluded)
        ),
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
