#!/usr/bin/env python3
"""Standalone two-pass NLR candidate discovery.

This is a self-contained reimplementation of the genome-search portion of
NLGenomeSweeper.  It does not import or execute NLGenomeSweeper.  The output
tree is compatible with the original tool so the existing nhmmer step can
continue to consume ``profiler/*consensus.txt.fa``.

Algorithm:
  1. tblastn the NB-ARC consensus proteins against the genome.
  2. Merge nearby hits, bridge short introns, and retain candidate regions
     whose BED length is greater than 80% of the subject coding length.
  3. Build species-specific consensus profiles from the first-pass candidates
     using tblastn, blastx, TransDecoder, MUSCLE, hmmbuild and hmmemit.
  4. Repeat the genome search with the original plus species-specific profiles.
  5. Merge both passes and write the original 10 kb-flanked compatibility files.

Only final files are retained by default.  BLAST databases, intermediate
alignments and tool logs stay in a temporary work directory and are removed
after a successful run.  Use ``--keep-work`` to retain them for debugging.
"""

import argparse
import csv
import gzip
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_CONSENSUS = SCRIPT_DIR / "data" / "combined_consensus.fa"
DEFAULT_PROFILE_REFERENCE = SCRIPT_DIR / "data" / "Vitis_vinifera_NB-ARC_consensus.NLG_based.fa"
REQUIRED_TOOLS = (
    "samtools",
    "makeblastdb",
    "tblastn",
    "blastx",
    "TransDecoder.LongOrfs",
    "TransDecoder.Predict",
    "muscle",
    "hmmbuild",
    "hmmemit",
)


class ToolError(RuntimeError):
    pass


class Logger:
    def __init__(self, path, log_dir):
        self.path = Path(path)
        self.log_dir = Path(log_dir)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.log_dir.mkdir(parents=True, exist_ok=True)
        self.handle = self.path.open("a", buffering=1)

    def info(self, message):
        stamp = time.strftime("%Y-%m-%d %H:%M:%S")
        self.handle.write("[{}] {}\n".format(stamp, message))

    def run(self, cmd, cwd=None, stdout=None, log_name="commands.log"):
        cmd = [str(item) for item in cmd]
        self.info("RUN " + " ".join(shlex.quote(item) for item in cmd))
        log_path = self.log_dir / log_name
        out_handle = None
        close_out = False
        try:
            with log_path.open("ab") as err_handle:
                if stdout is None:
                    out_handle = err_handle
                elif hasattr(stdout, "write"):
                    out_handle = stdout
                else:
                    out_handle = open(str(stdout), "wb")
                    close_out = True
                try:
                    proc = subprocess.run(
                        cmd,
                        cwd=str(cwd) if cwd is not None else None,
                        stdout=out_handle,
                        stderr=err_handle,
                    )
                finally:
                    if close_out and out_handle is not None:
                        out_handle.close()
            if proc.returncode != 0:
                raise ToolError(
                    "command failed with exit code {}: {} (log: {})".format(
                        proc.returncode,
                        " ".join(shlex.quote(item) for item in cmd),
                        log_path,
                    )
                )
        except Exception:
            self.info("FAILED; see {}".format(log_path))
            raise

    def close(self):
        self.handle.close()


def is_gzip(path):
    with open(str(path), "rb") as handle:
        return handle.read(2) == b"\x1f\x8b"


@contextmanager
def open_text(path):
    path = Path(path)
    if is_gzip(path):
        handle = gzip.open(str(path), "rt")
    else:
        handle = path.open("r")
    try:
        yield handle
    finally:
        handle.close()


def read_fasta(path):
    """Return an ordered list of (first-token-id, sequence)."""
    records = []
    name = None
    chunks = []
    with open_text(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks)))
    return records


def write_fasta(records, path, line_width=60):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as out:
        for name, seq in records:
            out.write(">{}\n".format(name))
            for start in range(0, len(seq), line_width):
                out.write(seq[start:start + line_width] + "\n")


def first_records(records):
    result = {}
    for name, seq in records:
        if name not in result:
            result[name] = seq
    return result


def group_records(records):
    result = defaultdict(list)
    for name, seq in records:
        result[name].append(seq)
    return result


def read_fai(path):
    index = {}
    with open(str(path)) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5:
                continue
            index[fields[0]] = {
                "length": int(fields[1]),
                "offset": int(fields[2]),
                "line_bases": int(fields[3]),
                "line_width": int(fields[4]),
            }
    return index


class GenomeAccessor:
    """Random access to an uncompressed FASTA using a samtools .fai index."""

    def __init__(self, fasta, fai):
        self.fasta = Path(fasta)
        self.index = read_fai(fai)
        self.handle = self.fasta.open("rb")

    def lengths(self):
        return {name: item["length"] for name, item in self.index.items()}

    def fetch(self, chrom, start, end):
        item = self.index.get(chrom)
        if item is None:
            raise KeyError("sequence not found in FASTA index: {}".format(chrom))
        start = max(1, int(start))
        end = min(int(end), item["length"])
        if end < start:
            return ""
        line_bases = item["line_bases"]
        line_width = item["line_width"]
        start_zero = start - 1
        line_number = start_zero // line_bases
        line_offset = start_zero % line_bases
        byte_offset = item["offset"] + line_number * line_width + line_offset
        wanted = end - start + 1
        rows = ((line_offset + wanted - 1) // line_bases) + 1
        self.handle.seek(byte_offset)
        raw = self.handle.read(rows * line_width)
        sequence = b"".join(raw.split()).decode("ascii", "replace")
        return sequence[:wanted]

    def close(self):
        self.handle.close()


def parse_blast(path):
    with open(str(path), newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) < 12:
                continue
            try:
                yield {
                    "q": row[0],
                    "s": row[1],
                    "length": int(row[3]),
                    "qstart": int(row[6]),
                    "qend": int(row[7]),
                    "sstart": int(row[8]),
                    "send": int(row[9]),
                    "evalue": float(row[10]),
                    "bits": float(row[11]),
                }
            except ValueError:
                continue


def merge_intervals(intervals, gap):
    """Merge BED-like intervals when the next start <= previous end + gap."""
    ordered = sorted(set(intervals), key=lambda item: (item[0], item[1], item[2]))
    if not ordered:
        return []
    merged = [[ordered[0][0], ordered[0][1], ordered[0][2]]]
    for chrom, start, end in ordered[1:]:
        previous = merged[-1]
        if chrom == previous[0] and start <= previous[2] + gap:
            previous[2] = max(previous[2], end)
        else:
            merged.append([chrom, start, end])
    return [tuple(item) for item in merged]


def merge_candidate_intervals(hits, max_intron):
    """Merge hits within 10 bp, then bridge introns while summing block lengths.

    NLGenomeSweeper carries the sum of the merged exon-block spans through the
    intron merge and uses that value for its 80% length filter.  It is not the
    final genomic span, which would incorrectly retain long intron-containing
    candidates.
    """
    blocks = merge_intervals(hits, 10)
    merged = []
    for chrom, start, end in blocks:
        block_length = end - start
        if merged and chrom == merged[-1][0] and start <= merged[-1][2] + max_intron:
            merged[-1][2] = max(merged[-1][2], end)
            merged[-1][3] += block_length
        else:
            merged.append([chrom, start, end, block_length])
    return [tuple(item) for item in merged]


def write_bed(intervals, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as out:
        for chrom, start, end in intervals:
            out.write("{}\t{}\t{}\n".format(chrom, start, end))


def read_bed(path):
    rows = []
    with open(str(path)) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            rows.append((fields[0], int(fields[1]), int(fields[2])))
    return rows


def extract_intervals(accessor, intervals, path, include_length=False):
    records = []
    for interval in intervals:
        chrom, start, end = interval[:3]
        sequence = accessor.fetch(chrom, start, end)
        if not sequence:
            continue
        block_length = interval[3] if len(interval) > 3 else end - start
        if include_length:
            name = "{}:{}-{},len,{}".format(chrom, start, end, block_length)
        else:
            name = "{}:{}-{}".format(chrom, start, end)
        records.append((name, sequence))
    write_fasta(records, path)
    return records


def parse_candidate_name(name):
    match = re.match(r"^(.*):(\d+)-(\d+)(?:,len,(\d+))?$", name)
    if not match:
        return None
    start = int(match.group(2))
    end = int(match.group(3))
    length = int(match.group(4)) if match.group(4) is not None else end - start
    return match.group(1), start, end, length


def candidate_pass(accessor, genome_db, query_fa, protein_db, profile_lengths,
                   args, logger, work, label):
    blast_out = work / "{}.tblastn.tsv".format(label)
    logger.info("{}: tblastn against genome".format(label))
    logger.run([
        "tblastn",
        "-query", query_fa,
        "-db", genome_db,
        "-outfmt", "6",
        "-evalue", str(args.evalue),
        "-num_threads", str(args.threads),
        "-out", blast_out,
    ], log_name="{}.tblastn.log".format(label))

    hits = []
    for hit in parse_blast(blast_out):
        start = min(hit["sstart"], hit["send"])
        end = max(hit["sstart"], hit["send"])
        hits.append((hit["s"], start, end))
    intervals = merge_candidate_intervals(hits, args.max_intron)
    logger.info("{}: {} merged genomic regions".format(label, len(intervals)))

    raw_bed = work / "{}.raw.bed".format(label)
    raw_fa = work / "{}.raw.fa".format(label)
    write_bed([(item[0], item[1], item[2]) for item in intervals], raw_bed)
    if not intervals:
        write_bed([], work / "{}.filtered.bed".format(label))
        write_fasta([], work / "{}.filtered.fa".format(label))
        return [], work / "{}.filtered.fa".format(label)
    extract_intervals(accessor=accessor, intervals=intervals,
                      path=raw_fa, include_length=True)

    filter_out = work / "{}.blastx.tsv".format(label)
    logger.info("{}: blastx length filter".format(label))
    logger.run([
        "blastx",
        "-query", raw_fa,
        "-db", protein_db,
        "-outfmt", "6",
        "-evalue", str(args.evalue),
        "-max_target_seqs", "1",
        "-num_threads", str(args.threads),
        "-out", filter_out,
    ], log_name="{}.blastx.log".format(label))

    kept = set()
    # The original script joins every unique query/subject pair, so any
    # passing subject is sufficient for the candidate region.
    for hit in parse_blast(filter_out):
        query = hit["q"]
        coords = parse_candidate_name(query)
        subject_length = profile_lengths.get(hit["s"])
        if coords is None or subject_length is None:
            continue
        chrom, start, end, block_length = coords
        # This deliberately follows the original NLGenomeSweeper test:
        # summed exon-block length > 0.8 * subject amino-acid length * 3.
        if block_length > args.min_fraction * subject_length * 3:
            kept.add((chrom, start, end))
    kept = merge_intervals(list(kept), 10)
    write_bed(kept, work / "{}.filtered.bed".format(label))
    extract_intervals(accessor=accessor, intervals=kept,
                      path=work / "{}.filtered.fa".format(label))
    logger.info("{}: {} candidates passed".format(label, len(kept)))
    return kept, work / "{}.filtered.fa".format(label)


def sanitize_candidate_names(records):
    return [(re.sub(r"[:-]", ".", name), seq) for name, seq in records]


def build_profiles(first_pass_fa, consensus_fa, args, logger, work):
    profile_dir = work / "profiler"
    profile_dir.mkdir(parents=True, exist_ok=True)
    first_pass_records = read_fasta(first_pass_fa)
    if not first_pass_records:
        logger.info("profile creation skipped: first pass produced no candidates")
        write_fasta([], profile_dir / "species_specific_domains.fa")
        return [], profile_dir / "species_specific_domains.fa"

    sanitized = sanitize_candidate_names(first_pass_records)
    cluster_search_fa = profile_dir / "sequences_cluster_search.fa"
    write_fasta(sanitized, cluster_search_fa)
    cluster_db = profile_dir / "sequences_cluster_search.db"
    logger.run([
        "makeblastdb", "-in", cluster_search_fa, "-dbtype", "nucl",
        "-out", cluster_db,
    ], log_name="profile.makeblastdb.log")

    consensus_blast = profile_dir / "consensus_blast.txt"
    logger.info("profile creation: extracting conserved domain regions")
    logger.run([
        "tblastn",
        "-query", consensus_fa,
        "-db", cluster_db,
        "-outfmt", "6",
        "-evalue", str(args.evalue),
        "-num_threads", str(args.threads),
        "-out", consensus_blast,
    ], log_name="profile.tblastn.log")

    regions = []
    for hit in parse_blast(consensus_blast):
        start = min(hit["sstart"], hit["send"])
        end = max(hit["sstart"], hit["send"])
        regions.append((hit["s"], start, end))
    regions = merge_intervals(regions, 50)
    regions = [item for item in regions if item[2] - item[1] > 200]
    if not regions:
        logger.info("profile creation: no domain regions passed the length filter")
        write_fasta([], profile_dir / "species_specific_domains.fa")
        return [], profile_dir / "species_specific_domains.fa"

    sanitized_lookup = {}
    for name, seq in first_pass_records:
        sanitized_lookup[name] = seq
    for name, seq in sanitized:
        sanitized_lookup[name] = seq
    consensus_records = []
    for subject, start, end in regions:
        sequence = sanitized_lookup.get(subject, "")
        if sequence:
            consensus_records.append((subject, sequence[start - 1:end]))
    consensus_regions_fa = profile_dir / "consensus.fa"
    write_fasta(consensus_records, consensus_regions_fa)
    logger.info("profile creation: {} domain regions".format(len(consensus_records)))

    reference_db = profile_dir / "consensus_reference.db"
    logger.run([
        "makeblastdb", "-in", consensus_fa, "-dbtype", "prot",
        "-out", reference_db,
    ], log_name="profile.makeblastdb.log")
    cluster_blast = profile_dir / "consensus_blast_clustering.txt"
    logger.run([
        "blastx",
        "-query", consensus_regions_fa,
        "-db", reference_db,
        "-outfmt", "6",
        "-evalue", str(args.evalue),
        "-max_target_seqs", "1",
        "-num_threads", str(args.threads),
        "-out", cluster_blast,
    ], log_name="profile.blastx.log")

    clusters = defaultdict(list)
    # The original shell implementation writes every blastx row into its
    # subject-specific cluster file, including multiple HSPs for one query.
    for hit in parse_blast(cluster_blast):
        clusters[hit["s"]].append(hit["q"])

    consensus_lookup = first_records(consensus_records)
    profile_records = []
    cluster_files = []
    for index, subject in enumerate(sorted(clusters), 1):
        safe_subject = re.sub(r"[^A-Za-z0-9_.-]+", "_", subject)
        cluster_name = "consensus_clusters.{}.txt".format(safe_subject)
        cluster_fa = profile_dir / "{}.fa".format(cluster_name)
        cluster_records = []
        for query in clusters[subject]:
            sequence = consensus_lookup.get(query)
            if sequence:
                cluster_records.append((query, sequence))
        write_fasta(cluster_records, cluster_fa)
        cluster_files.append(cluster_fa)
        if not cluster_records:
            continue

        logger.info("profile creation: cluster {}/{} ({})".format(
            index, len(clusters), subject
        ))
        try:
            logger.run(
                ["TransDecoder.LongOrfs", "-m", "50", "-t", cluster_fa.name],
                cwd=profile_dir,
                log_name="profile.transdecoder.log",
            )
            logger.run(
                [
                    "TransDecoder.Predict", "--no_refine_starts",
                    "--single_best_only", "-t", cluster_fa.name,
                ],
                cwd=profile_dir,
                log_name="profile.transdecoder.log",
            )
            pep = profile_dir / "{}.transdecoder.pep".format(cluster_fa.name)
            if not pep.is_file() or pep.stat().st_size == 0:
                logger.info("profile creation: no peptide for {}".format(subject))
                continue
            muscle_alignment = profile_dir / "{}.muscle.clw".format(cluster_name)
            logger.run(
                ["muscle", "-clw", "-in", pep.name, "-out", muscle_alignment.name],
                cwd=profile_dir,
                log_name="profile.muscle.log",
            )
            hmm_file = profile_dir / "{}.profile.hmm".format(cluster_name)
            logger.run(
                [
                    "hmmbuild", "-n", "{}.profile".format(cluster_name),
                    hmm_file.name, muscle_alignment.name,
                ],
                cwd=profile_dir,
                log_name="profile.hmmbuild.log",
            )
            profile_fa = profile_dir / "{}.profile.fa".format(cluster_name)
            logger.run(
                ["hmmemit", "-c", hmm_file.name],
                cwd=profile_dir,
                stdout=profile_fa,
                log_name="profile.hmmemit.log",
            )
            profile_records.extend(read_fasta(profile_fa))
        except (ToolError, OSError) as exc:
            logger.info("WARNING profile cluster {} skipped: {}".format(subject, exc))

    all_profiles_fa = profile_dir / "consensus_clusters.fa"
    write_fasta(profile_records, all_profiles_fa)
    species_records = [
        (name, seq) for name, seq in profile_records
        if len(seq) >= args.min_profile_aa
    ]
    species_fa = profile_dir / "species_specific_domains.fa"
    write_fasta(species_records, species_fa)
    logger.info(
        "profile creation: {} profiles retained (>= {} aa)".format(
            len(species_records), args.min_profile_aa
        )
    )
    return species_records, species_fa


def combine_consensus(base_records, species_records, work):
    combined = list(base_records) + list(species_records)
    path = work / "combined_consensus.fa"
    write_fasta(combined, path)
    return path, combined


def flank_intervals(intervals, lengths, flank):
    rows = []
    for chrom, start, end in intervals:
        chrom_length = lengths.get(chrom)
        if chrom_length is None:
            continue
        new_start = max(0, start - flank)
        new_end = min(chrom_length, end + flank)
        if new_end > new_start:
            rows.append((chrom, new_start, new_end))
    return sorted(set(rows), key=lambda item: (item[0], item[1], item[2]))


def write_position_list(intervals, path):
    with open(str(path), "w") as out:
        for chrom, start, end in intervals:
            out.write("{}:{}-{}\n".format(chrom, start, end))


def write_extended_bed(intervals, path):
    with open(str(path), "w") as out:
        for index, (chrom, start, end) in enumerate(intervals, 1):
            out.write("{}\t{}\t{}\tNLG_region_{:06d}\n".format(
                chrom, start, end, index
            ))


def copy_file(source, destination):
    source = Path(source)
    if source.is_file():
        destination = Path(destination)
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(str(source), str(destination))


def ensure_tools():
    missing = [tool for tool in REQUIRED_TOOLS if shutil.which(tool) is None]
    if missing:
        raise SystemExit(
            "missing required tools: {}\nSet PATH to the nlgs3 environment first.".format(
                ", ".join(missing)
            )
        )


def build_parser():
    parser = argparse.ArgumentParser(
        description="Standalone NLGenomeSweeper-compatible NLR candidate discovery"
    )
    parser.add_argument("--genome", required=True, help="Genome FASTA or FASTA.gz")
    parser.add_argument("--out", required=True, help="Output directory")
    parser.add_argument("--threads", type=int, default=20)
    parser.add_argument("--max-intron", type=int, default=1000)
    parser.add_argument("--evalue", type=float, default=1e-4)
    parser.add_argument("--min-fraction", type=float, default=0.8)
    parser.add_argument("--min-profile-aa", type=int, default=200)
    parser.add_argument("--flank-bp", type=int, default=10000)
    parser.add_argument("--consensus", default=str(DEFAULT_CONSENSUS))
    parser.add_argument("--profile-reference", default=str(DEFAULT_PROFILE_REFERENCE))
    parser.add_argument(
        "--overwrite", action="store_true",
        help="Replace an existing <out>/NLGenomeSweeper directory",
    )
    parser.add_argument(
        "--keep-work", action="store_true",
        help="Keep BLAST databases, tool logs and other temporary files",
    )
    parser.add_argument(
        "--keep-intermediates", action="store_true",
        help="Keep TransDecoder, MUSCLE and HMM intermediates in the final tree",
    )
    parser.add_argument("--no-fasta", action="store_true", help="Do not write flanked FASTA")
    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be >= 1")
    if args.flank_bp < 0:
        parser.error("--flank-bp must be >= 0")
    ensure_tools()

    genome = Path(args.genome).resolve()
    out = Path(args.out).resolve()
    consensus = Path(args.consensus).resolve()
    profile_reference = Path(args.profile_reference).resolve()
    if not genome.is_file():
        raise SystemExit("genome not found: {}".format(genome))
    if not consensus.is_file():
        raise SystemExit("consensus FASTA not found: {}".format(consensus))

    out.mkdir(parents=True, exist_ok=True)
    legacy_root = out / "NLGenomeSweeper"
    if legacy_root.exists():
        if not args.overwrite:
            raise SystemExit(
                "output already exists: {} (use --overwrite to replace it)".format(
                    legacy_root
                )
            )
        shutil.rmtree(str(legacy_root))

    timestamp = time.strftime("%Y%m%d_%H%M%S")
    work = out / ".nlgs_work_{}_{}".format(timestamp, os.getpid())
    work.mkdir(parents=True)
    log_dir = work / "logs"
    logger = Logger(out / "nlgs.log", log_dir)

    accessor = None
    try:
        logger.info("genome={}".format(genome))
        logger.info(
            "threads={} max_intron={} evalue={} min_fraction={} "
            "min_profile_aa={} flank_bp={}".format(
                args.threads, args.max_intron, args.evalue, args.min_fraction,
                args.min_profile_aa, args.flank_bp,
            )
        )

        if is_gzip(genome):
            genome_seq = work / "genome.fa"
            logger.info("decompressing genome")
            with gzip.open(str(genome), "rb") as source:
                with genome_seq.open("wb") as destination:
                    shutil.copyfileobj(source, destination)
        else:
            genome_seq = genome

        fai = work / "genome.fa.fai"
        logger.run(
            ["samtools", "faidx", "--fai-idx", fai, genome_seq],
            log_name="samtools.log",
        )
        accessor = GenomeAccessor(genome_seq, fai)

        genome_db = work / "genome_db"
        logger.run([
            "makeblastdb", "-in", genome_seq, "-dbtype", "nucl", "-out", genome_db,
        ], log_name="genome.makeblastdb.log")

        base_records = read_fasta(consensus)
        if not base_records:
            raise SystemExit("consensus FASTA is empty: {}".format(consensus))
        base_fa = work / "consensus.fa"
        write_fasta(base_records, base_fa)
        base_db = work / "consensus_db"
        logger.run([
            "makeblastdb", "-in", base_fa, "-dbtype", "prot", "-out", base_db,
        ], log_name="consensus.makeblastdb.log")
        base_lengths = {name: len(seq) for name, seq in base_records}

        first_intervals, first_fa = candidate_pass(
            accessor, genome_db, base_fa, base_db, base_lengths,
            args, logger, work, "first_pass",
        )

        species_records, species_fa = build_profiles(
            first_fa, base_fa, args, logger, work
        )
        combined_fa, combined_records = combine_consensus(
            base_records, species_records, work
        )
        combined_db = work / "combined_consensus_db"
        logger.run([
            "makeblastdb", "-in", combined_fa, "-dbtype", "prot", "-out", combined_db,
        ], log_name="consensus.makeblastdb.log")
        combined_lengths = {name: len(seq) for name, seq in combined_records}
        second_intervals, second_fa = candidate_pass(
            accessor, genome_db, combined_fa, combined_db, combined_lengths,
            args, logger, work, "second_pass",
        )

        final_intervals = merge_intervals(first_intervals + second_intervals, 10)
        logger.info("final merged candidates: {}".format(len(final_intervals)))

        genome_search = legacy_root / "01_candidate_identification" / "genome_search"
        domain_dir = legacy_root / "02_domain_identification"
        first_dir = genome_search / "first_pass"
        second_dir = genome_search / "second_pass"
        final_profiler_dir = genome_search / "profiler"
        first_dir.mkdir(parents=True, exist_ok=True)
        second_dir.mkdir(parents=True, exist_ok=True)
        final_profiler_dir.mkdir(parents=True, exist_ok=True)
        domain_dir.mkdir(parents=True, exist_ok=True)

        write_bed(first_intervals, first_dir / "All_candidates.bed")
        copy_file(first_fa, first_dir / "All_candidates.fa")
        copy_file(base_fa, first_dir / "pfam_NB-ARC.fa")
        write_bed(second_intervals, second_dir / "All_candidates.bed")
        copy_file(second_fa, second_dir / "All_candidates.fa")
        copy_file(combined_fa, second_dir / "pfam_NB-ARC.fa")

        for cluster_fa in sorted((work / "profiler").glob("consensus_clusters.*.txt.fa")):
            copy_file(cluster_fa, final_profiler_dir / cluster_fa.name)
        if args.keep_intermediates:
            for item in sorted((work / "profiler").iterdir()):
                if item.is_file():
                    copy_file(item, final_profiler_dir / item.name)
        copy_file(species_fa, final_profiler_dir / species_fa.name)
        copy_file(species_fa, genome_search / "Species_specific_consensus.fa")
        copy_file(profile_reference, genome_search / "profiler_file.fa")

        merged_bed = genome_search / "All_candidates.bed"
        write_bed(final_intervals, merged_bed)
        copy_file(merged_bed, genome_search / "candidate_sites.bed")
        merged_fa = genome_search / "All_candidates.fa"
        extraction = extract_intervals(
            accessor=accessor, intervals=final_intervals, path=merged_fa,
            include_length=False,
        )
        logger.info("merged candidate sequences: {}".format(len(extraction)))

        lengths = accessor.lengths()
        flanked = flank_intervals(final_intervals, lengths, args.flank_bp)
        flanked_bed = genome_search / "Candidate_sites.wflanking.txt"
        write_position_list(flanked, flanked_bed)
        flanked_records = []
        if not args.no_fasta:
            flanked_records = extract_intervals(
                accessor=accessor, intervals=flanked,
                path=genome_search / "Candidate_sites.with_flanking.fa",
                include_length=False,
            )
        copy_file(
            genome_search / "Candidate_sites.with_flanking.fa",
            domain_dir / "Candidate_sites.with_flanking.fa",
        )
        copy_file(merged_bed, domain_dir / "All_candidates.bed")
        copy_file(species_fa, legacy_root / "Species_specific_consensus.fa")

        species_output = [
            (
                name.replace("consensus_clusters.", "").replace(".txt", ""),
                seq,
            )
            for name, seq in species_records
        ]
        write_fasta(species_output, legacy_root / "Species_specific_consensus.fa")

        write_bed(final_intervals, out / "candidates.raw.bed")
        write_extended_bed(flanked, out / "candidates.{}bp.bed".format(args.flank_bp))
        if flanked_records:
            write_fasta(flanked_records, out / "candidate_regions.fa")

        status = "ok" if final_intervals else "no_candidates"
        with (out / "summary.tsv").open("w") as summary:
            summary.write("metric\tvalue\n")
            summary.write("status\t{}\n".format(status))
            summary.write("genome\t{}\n".format(genome))
            summary.write("threads\t{}\n".format(args.threads))
            summary.write("max_intron\t{}\n".format(args.max_intron))
            summary.write("flank_bp\t{}\n".format(args.flank_bp))
            summary.write("first_pass_candidates\t{}\n".format(len(first_intervals)))
            summary.write("second_pass_candidates\t{}\n".format(len(second_intervals)))
            summary.write("final_candidates\t{}\n".format(len(final_intervals)))
            summary.write("flanked_regions\t{}\n".format(len(flanked)))
            summary.write("species_profiles\t{}\n".format(len(species_records)))
            summary.write("legacy_output\t{}\n".format(legacy_root))
            summary.write("work_dir\t{}\n".format(
                str(work) if args.keep_work else "removed"
            ))
        (out / "nlgs3_complete.flag").write_text(
            "{}\n{}\n".format(status, time.strftime("%Y-%m-%d %H:%M:%S"))
        )
        logger.info("complete: status={} candidates={}".format(status, len(final_intervals)))
    finally:
        if accessor is not None:
            accessor.close()
        logger.close()
        if work.exists() and not args.keep_work:
            shutil.rmtree(str(work))

    return 0


if __name__ == "__main__":
    sys.exit(main())
