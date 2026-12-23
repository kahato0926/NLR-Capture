#!/usr/bin/env python3
import csv
import gzip
import re
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from filter_valid_proteins import VALID_AA, protein_id, read_records


def open_text(path):
    with open(path, 'rb') as handle:
        compressed = handle.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if compressed else open(path, encoding='utf-8')


def write_rows(path, header, rows):
    with path.open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)


def genome_lengths(path):
    lengths = {}
    name = None
    with open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                name = line[1:].split()[0] if line[1:].strip() else ''
                if not name or name in lengths:
                    raise ValueError(f'FASTA line {number}: empty or duplicate ID {name}')
                lengths[name] = 0
            elif not name or not re.fullmatch('[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+', line):
                raise ValueError(f'FASTA line {number}: invalid DNA or missing header')
            else:
                lengths[name] += len(line)
    if not lengths or not all(lengths.values()):
        raise ValueError('Empty genome or sequence')
    return lengths


def features(path):
    with open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            if line.strip() == '##FASTA':
                break
            if not line.strip() or line.startswith('#'):
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) != 9 or fields[6] not in ('+', '-', '.', '?'):
                raise ValueError(f'{path}:{number}: expected 9 GFF3 columns and a valid strand')
            attrs = dict(item.split('=', 1) for item in fields[8].split(';') if '=' in item)
            yield fields, attrs.get('ID'), attrs.get('Parent', '').split(',') if attrs.get('Parent') else []


def check_input(out, genome, annotation, pep):
    lengths = genome_lengths(genome)
    qc = out / 'qc'
    qc.mkdir(exist_ok=True)
    counts = Counter()
    ids = {}
    parents = set()
    genes = set()
    transcripts = set()
    if annotation:
        with (qc / 'annotation.gff').open('w') as cleaned:
            for fields, ident, links in features(annotation):
                chrom, kind = fields[0], fields[2]
                if not 1 <= int(fields[3]) <= int(fields[4]) <= lengths.get(chrom, 0):
                    raise ValueError(f'Unknown sequence or invalid interval: {chrom}:{fields[3]}-{fields[4]}')
                if kind in ('gene', 'mRNA', 'transcript') and not ident:
                    raise ValueError(f'Missing {kind} ID: {chrom}:{fields[3]}')
                if ident:
                    key = (kind, chrom, fields[6])
                    if ident in ids and (ids[ident] != key or kind in ('gene', 'mRNA', 'transcript')):
                        raise ValueError(f'Conflicting or duplicate ID: {ident}')
                    ids[ident] = key
                if kind == 'gene':
                    genes.add(ident)
                if kind in ('mRNA', 'transcript'):
                    if not links:
                        raise ValueError(f'Missing transcript Parent: {ident}')
                    transcripts.update(links)
                parents.update(links)
                counts[kind] += 1
                cleaned.write('\t'.join(fields) + '\n')
        if not counts or not counts['CDS']:
            raise ValueError('GFF3 CDS records are required to translate the final combined annotation')
        missing = parents.difference(ids) | (transcripts - genes)
        if missing:
            raise ValueError(f'Unresolved Parent or non-gene transcript parent: {sorted(missing)[:5]}')
        if genes - transcripts:
            print(f'WARNING: {len(genes - transcripts)} genes without mRNA/transcript', file=sys.stderr)
        print(f"GFF validation passed: {counts['CDS']} CDS")
    stats = dict(genome_sequences=len(lengths), genome_bp=sum(lengths.values()),
                 genome_genes=len(genes), genome_transcripts=counts['mRNA'] + counts['transcript'],
                 genome_cds=counts['CDS'], genes_without_transcript=len(genes - transcripts))
    write_rows(qc / 'input_summary.tsv', 'metric count', stats.items())


def proteins(path):
    records = read_records(path)
    result = {protein_id(header): seq.upper() for header, seq in records}
    if len(records) != len(result) or '' in result:
        raise ValueError(f'Duplicate or empty protein IDs in {path}')
    return result


def overlaps(genes):
    active = []
    for chrom, start, end, source, ident in sorted(genes):
        active = [row for row in active if row[0] == chrom and row[1] >= start]
        for _, right, other, name in active:
            yield chrom, other, name, source, ident, min(end, right) - start + 1
        active.append((chrom, end, source, ident))


def check_final(out, annotated, original):
    qc, final, work = out / 'qc', out / 'final', out / 'resistify_work'
    with (qc / 'input_summary.tsv').open() as handle:
        stats = {row['metric']: int(row['count']) for row in csv.DictReader(handle, delimiter='\t')}
    checks, excluded, tables = {}, [], []
    sources = [('origin', 'origin_valid_proteins.pep'), ('helixer_add', 'helixer_nonoverlap_genes.valid.pep')] if annotated else [('liftoff', 'liftoff_valid_proteins.pep')]
    for name, valid in sources:
        kept = len(proteins(work / valid)) if (work / valid).exists() else 0
        report = work / f'{name}_excluded_proteins.tsv'
        rejected = set()
        if report.exists():
            with report.open() as handle:
                rejected = {row['protein_id'] for row in csv.DictReader(handle, delimiter='\t')}
        tables.append((name, kept + len(rejected), kept, len(rejected)))
        stats[f'{name}_valid_proteins'] = kept
        stats[f'{name}_excluded_proteins'] = len(rejected)
        if name == 'origin':
            checks['origin_filter_accounting'] = len(proteins(original)) == kept + len(rejected)
            annotation = qc / 'annotation.gff'
        else:
            annotation = out / 'helixer/liftoff_helixer.gff'
        isoforms = defaultdict(set)
        for fields, ident, parents in features(annotation):
            if fields[2] in ('mRNA', 'transcript'):
                for parent in parents:
                    isoforms[parent].add(ident)
        excluded.extend((name, gene) for gene, ids in isoforms.items() if ids <= rejected)
    write_rows(qc / 'protein_filter_summary.tsv', 'source total kept excluded', tables)
    write_rows(qc / 'excluded_genes.tsv', 'source gene_id', excluded)
    intervals = []
    if annotated:
        for source, filename in [('origin', 'origin_nlr.gff'), ('add', 'helixer_add_nlr.gff')]:
            genes = [(row[0], int(row[3]), int(row[4]), source, ident)
                     for row, ident, _ in features(final / filename) if row[2] == 'gene']
            stats[f'{source}_nlr_genes'] = len(genes)
            intervals.extend(genes)
        combined = final / 'combined_nlr.gff'
        records = list(features(combined))
        genes = [ident for row, ident, _ in records if row[2] == 'gene']
        transcripts = [ident for row, ident, _ in records if row[2] in ('mRNA', 'transcript')]
        translated = proteins(final / 'combined_nlr.pep')
        with (final / 'results.tsv').open() as handle:
            hits = [row['Sequence'] for row in csv.DictReader(handle, delimiter='\t')]
        checks['classification_protein_ids'] = len(hits) == len(translated) and set(hits) == set(translated)
        stats.update(combined_nlr_genes=len(genes), combined_proteins=len(translated))
        checks['combined_genes'] = len(genes) == len(set(genes)) == len(intervals) and set(genes) == {row[-1] for row in intervals}
        linked = {parent for row, _, parents in records if row[2] in ('mRNA', 'transcript') for parent in parents}
        checks['gene_transcript_links'] = linked == set(genes)
        checks['transcript_protein_ids'] = len(transcripts) == len(translated) and set(transcripts) == set(translated)
        checks['protein_quality'] = all(seq.startswith('M') and set(seq) <= VALID_AA for seq in translated.values())
        if records:
            with tempfile.TemporaryDirectory(dir=qc) as tmp:
                fresh = Path(tmp) / 'check.pep'
                subprocess.run(['gffread', '-y', str(fresh), '-g', str(out / 'tmp.fa'), str(combined)], check=True)
                checks['retranslation'] = proteins(fresh) == translated
    else:
        result = out / 'helixer/helixer_resistify/results.tsv'
        with result.open() as handle:
            stats['resistify_hits'] = sum(1 for row in csv.DictReader(handle, delimiter='\t'))
        checks['liftoff_filter_accounting'] = len(proteins(out / 'helixer/liftoff_helixer.pep')) == sum(row[1] for row in tables)
    pairs = list(overlaps(intervals))
    write_rows(qc / 'overlaps.tsv', 'seqid source1 gene1 source2 gene2 bp', pairs)
    stats['overlapping_pairs'] = len(pairs)
    checks['no_origin_add_overlap'] = not any(row[1] != row[3] for row in pairs)
    write_rows(qc / 'final_validation.tsv', 'check status', ((key, 'PASS' if value else 'FAIL') for key, value in checks.items()))
    write_rows(out / 'summary.tsv', 'metric count', stats.items())
    if not all(checks.values()):
        raise ValueError(f'Final validation failed; inspect {qc}/final_validation.tsv')


if __name__ == '__main__':
    try:
        if sys.argv[1] == 'input':
            check_input(Path(sys.argv[2]), *sys.argv[3:])
        else:
            check_final(Path(sys.argv[2]), sys.argv[3] == 'true', Path(sys.argv[4]))
    except (ValueError, OSError) as error:
        sys.exit(f'ERROR: {error}')
