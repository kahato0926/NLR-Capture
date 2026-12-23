import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import qc


class ReleaseTest(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)
        self.genome = self.folder / 'test.fa'
        self.genome.write_text('>chr1\nATGAAATAA\n')
        self.gff = self.folder / 'test.gff'
        self.gff.write_text('##gff-version 3\n \t \n\n'
                            'chr1\ttest\tgene\t1\t9\t.\t+\t.\tID=gene1\n'
                            'chr1\ttest\tmRNA\t1\t9\t.\t+\t.\tID=tx1;Parent=gene1\n'
                            'chr1\ttest\tmRNA\t1\t9\t.\t+\t.\tID=tx2;Parent=gene1\n'
                            'chr1\ttest\tCDS\t1\t3\t.\t+\t0\tID=cds;Parent=tx1,tx2\n'
                            'chr1\ttest\tCDS\t4\t9\t.\t+\t0\tID=cds;Parent=tx1,tx2\n'
                            '##FASTA\n>chr1\nATGAAATAA\n')

    def test_blank_lines_multisegment_and_shared_parent(self):
        qc.check_input(self.folder, self.genome, self.gff, '')
        normalized = self.folder / 'qc/annotation.gff'
        self.assertNotIn('##FASTA', normalized.read_text())
        ids = self.folder / 'ids'
        ids.write_text('tx2\n')
        result = self.folder / 'kept.gff'
        subprocess.run([sys.executable, ROOT / 'scripts/extract.py', '-g', normalized,
                        '-l', ids, '--all', '-o', result], check=True)
        self.assertNotIn('tx1', result.read_text())
        self.assertEqual(result.read_text().count('Parent=tx2'), 2)

    def test_input_errors(self):
        original = self.gff.read_text()
        for bad in ['Parent=unknown', 'Parent=tx1,tx2\textra']:
            self.gff.write_text(original.replace('Parent=tx1,tx2', bad))
            with self.assertRaises(ValueError):
                qc.check_input(self.folder, self.genome, self.gff, '')
        self.gff.write_text(original.replace('\t9\t', '\t10\t'))
        with self.assertRaises(ValueError):
            qc.check_input(self.folder, self.genome, self.gff, '')
        for text in ['>chr1\nATG\n>chr1\nAAA\n', '>chr1\nAT>G\n', '>chr1\n']:
            self.genome.write_text(text)
            with self.assertRaises(ValueError):
                qc.genome_lengths(self.genome)

    def test_filter(self):
        source = self.folder / 'test.pep'
        source.write_text('>tx1\nAX\n>tx2\nma\n>tx3\nMX\n>tx4\nM*\n>tx5\nM.\n>tx6\n')
        result = self.folder / 'valid.pep'
        subprocess.run([sys.executable, ROOT / 'scripts/filter_valid_proteins.py',
                        '-i', source, '-o', result], check=True)
        self.assertEqual(qc.proteins(result), {'tx2': 'MA'})

    def test_intervals(self):
        pairs = list(qc.overlaps([('a', 1, 9, 'origin', 'first'), ('a', 9, 11, 'add', 'second'),
                                  ('b', 1, 9, 'add', 'third')]))
        self.assertEqual(pairs, [('a', 'origin', 'first', 'add', 'second', 1)])

    def test_zero_hits_and_bad_results_id(self):
        qc.check_input(self.folder, self.genome, self.gff, '')
        for name in ('final', 'resistify_work', 'helixer'):
            (self.folder / name).mkdir()
        for name in ('combined_nlr.gff', 'origin_nlr.gff', 'helixer_add_nlr.gff', 'combined_nlr.pep'):
            (self.folder / 'final' / name).touch()
        (self.folder / 'helixer/liftoff_helixer.gff').touch()
        result = self.folder / 'final/results.tsv'
        result.write_text('Sequence\tLength\n')
        original = self.folder / 'original.pep'
        original.write_text('>tx1\nMA\n')
        (self.folder / 'resistify_work/origin_valid_proteins.pep').write_text(original.read_text())
        qc.check_final(self.folder, True, original)
        result.write_text('Sequence\tLength\nmissing\t2\n')
        with self.assertRaisesRegex(ValueError, 'Final validation failed'):
            qc.check_final(self.folder, True, original)

    def test_genome_only(self):
        qc.check_input(self.folder, self.genome, '', '')
        results = self.folder / 'helixer/helixer_resistify'
        results.mkdir(parents=True)
        work = self.folder / 'resistify_work'
        work.mkdir()
        (results / 'results.tsv').write_text('Sequence\tLength\ntx1\t2\n')
        (results.parent / 'liftoff_helixer.gff').touch()
        (results.parent / 'liftoff_helixer.pep').write_text('>tx1\nMA\n')
        (work / 'liftoff_valid_proteins.pep').write_text('>tx1\nMA\n')
        qc.check_final(self.folder, False, None)
        self.assertIn('resistify_hits\t1', (self.folder / 'summary.tsv').read_text())

    def test_sif_cleanup_and_arguments(self):
        runtime = self.folder / 'runtime'
        runtime.write_text('#!/bin/bash\nset -eu\ntest -d "$APPTAINER_TMPDIR"\n'
                           'echo "$APPTAINER_TMPDIR"\nprintf "%s\\n" "$@"\nexit 17\n')
        runtime.chmod(0o755)
        env = dict(os.environ, HELIXER_MODE='sif', CONTAINER_RUNTIME=str(runtime),
                   APPTAINER_TMPDIR=str(self.folder), HELIXER_SIF=str(self.genome),
                   HELIXER_EXTRA_ARGS='--batch-size 2')
        result = subprocess.run(['bash', ROOT / 'scripts/helixer.sh', self.genome, self.folder / 'out.gff'],
                                env=env, capture_output=True, text=True)
        self.assertEqual(result.returncode, 17, result.stderr)
        tmp = Path(result.stdout.splitlines()[0])
        self.assertEqual(tmp.parent, self.folder)
        self.assertFalse(tmp.exists())
        self.assertTrue(self.genome.exists())
        self.assertIn('--batch-size\n2\n', result.stdout)

    def test_read_only_plan(self):
        config = self.folder / 'test.config'
        conda = self.folder / 'etc/profile.d/conda.sh'
        conda.parent.mkdir(parents=True)
        conda.touch()
        config.write_text(f'CONDA_ROOT={self.folder}\nCONDA_ENV={self.folder}\nSLOP_BP=5\nTHREADS=1\n'
                          'LIFTOFF_CONDA_ENV=$CONDA_ENV\nRESISTIFY_CONDA_ENV=$CONDA_ENV\n')
        dest = self.folder / 'unused/run'
        result = subprocess.run(['bash', ROOT / 'nlr_capture.sh', '--config', config, '--genome', self.genome,
                                 '--out', dest, '--dry-run', '--rerun-from', 'step9'], cwd=self.folder,
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout.count('/10]'), 10)
        self.assertFalse(dest.parent.exists())

    def test_resume(self):
        subprocess.run(['bash', '-euc', '''
            source pipeline/log.sh
            source pipeline/resume.sh
            SCRIPT_DIR=$PWD/pipeline PIPELINE_ROOT=$PWD OUT_DIR=$1
            GENOME_FILE_first=$1/test.fa SOURCE_GFF=$1/test.gff PEP_INPUT='' PEP_FILE=$1/pep
            CONDA_ENV=env THREADS=1 RESUME=true RERUN_FROM='' DRY_RUN=false HELIXER_LINEAGE=land_plant
            mkdir -p "$OUT_DIR/logs/resume"
            times=$1/times run_id=test
            touch "$PEP_FILE"
            make_pep() { cp "$GENOME_FILE_first" "$PEP_FILE"; }
            run_stage step1 make_pep
            [[ $LAST_ACTION == RUN ]]
            dirty=false stage_number=0
            run_stage step1 false
            [[ $LAST_ACTION == SKIP ]]
            touch "$OUT_DIR/logs/resume/validation.done"
            stage_number=0 RERUN_FROM=step1
            run_stage step1 make_pep
            [[ $LAST_ACTION == RUN && ! -f $OUT_DIR/logs/resume/validation.done ]]
            dirty=false stage_number=0 RERUN_FROM=''
            truncate -s 0 "$PEP_FILE"
            run_stage step1 make_pep
            [[ $LAST_ACTION == RUN ]]
        ''', 'test', self.folder], cwd=ROOT, check=True)
