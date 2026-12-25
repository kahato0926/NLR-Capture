"""Scheduler and phase-boundary tests; no Slurm cluster or GPU required."""
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


class SlurmTest(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory(prefix="nlrc slurm ")
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)
        self.genome = self.folder / "genome with spaces.fa"
        self.genome.write_text(">chr1\nATGAAATAA\n")
        self.config = self.folder / "pipe.config"
        self.config.write_text(f"PIPELINE_ROOT={shlex.quote(str(ROOT))}\nTHREADS=2\n")
        self.spec = self.folder / "slurm.json"
        self.settings = {
            "account": "lab", "qos": "normal",
            "prepare": {"partition": "cpu", "mem": "4G", "time": "01:00:00"},
            "helixer": {"partition": "gpu", "mem": "8G", "time": "02:00:00", "gres": "gpu:a100:1"},
            "finish": {"partition": "cpu", "mem": "4G", "time": "01:00:00"},
        }
        self.spec.write_text(json.dumps(self.settings))
        self.output = self.folder / "results with spaces"
        self.bin = self.folder / "bin"
        self.bin.mkdir()
        self.events = self.folder / "events.jsonl"
        self.env = dict(os.environ, PATH=str(self.bin) + os.pathsep + os.environ["PATH"],
                        FAKE_EVENTS=str(self.events), FAKE_FOLDER=str(self.folder))

    def run_launcher(self, *extra, check=True):
        result = subprocess.run(
            ["bash", str(ROOT / "nlr_capture_slurm.sh"), "--config", str(self.config),
             "--slurm-config", str(self.spec), "--genome", str(self.genome),
             "--out", str(self.output), *extra],
            cwd=self.folder, env=self.env, text=True, capture_output=True)
        if check:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return result

    def scheduler(self):
        script = '''#!/usr/bin/env python3
import json, os, sys
from pathlib import Path
name=Path(sys.argv[0]).name
folder=Path(os.environ['FAKE_FOLDER'])
with open(os.environ['FAKE_EVENTS'], 'a') as f:
    f.write(json.dumps([name, sys.argv[1:]])+'\\n')
if name == 'squeue':
    print(os.environ.get('FAKE_ACTIVE', ''))
elif name == 'sbatch':
    count=folder/'counter'
    n=int(count.read_text())+1 if count.exists() else 101
    count.write_text(str(n))
    if os.environ.get('FAKE_FAIL') == str(n):
        print('simulated rejection',file=sys.stderr)
        sys.exit(1)
    print(str(n)+';cluster')
'''
        for name in ("sbatch", "squeue", "scancel"):
            path = self.bin / name
            path.write_text(script)
            path.chmod(0o755)

    def test_preview_is_read_only_and_quotes_paths(self):
        result = self.run_launcher("--resume", "--rerun-from", "step9", "--dry-run")
        self.assertFalse(self.output.exists())
        self.assertFalse(Path(str(self.output) + ".slurm").exists())
        self.assertEqual(result.stdout.count("sbatch --parsable"), 3)
        self.assertIn("--dependency=afterok:<prepare_job_id>", result.stdout)
        self.assertIn("--gres=gpu:a100:1", result.stdout)
        self.assertEqual(result.stdout.count("--rerun-from step9"), 3)
        for phase in ("prepare", "helixer", "finish"):
            self.assertIn("NLR_CAPTURE_SLURM_PHASE=" + phase, result.stdout)

    def test_submit_snapshots_dependencies_and_duplicate_guard(self):
        self.scheduler()
        result = self.run_launcher()
        events = [json.loads(line) for line in self.events.read_text().splitlines()]
        submitted = [args for name, args in events if name == "sbatch"]
        self.assertEqual(len(submitted), 3)
        self.assertFalse(any(s.startswith("--dependency") for s in submitted[0]))
        self.assertIn("--dependency=afterok:101", submitted[1])
        self.assertIn("--dependency=afterok:102", submitted[2])
        self.assertIn("--gres=none", submitted[0])
        base = Path(str(self.output) + ".slurm")
        attempts = [p for p in base.iterdir() if p.is_dir()]
        self.assertEqual(len(attempts), 1)
        snapshot = attempts[0] / "pipe.config"
        self.assertEqual(snapshot.read_bytes(), self.config.read_bytes())
        self.assertEqual(snapshot.stat().st_mode & 0o222, 0)
        self.assertNotIn("--resume", (attempts[0] / "prepare.sbatch").read_text())
        self.assertIn("--resume", (attempts[0] / "helixer.sbatch").read_text())
        self.assertFalse(self.output.exists())
        self.env["FAKE_ACTIVE"] = "101\n103"
        duplicate = self.run_launcher(check=False)
        self.assertNotEqual(duplicate.returncode, 0)
        self.assertIn("queued/running jobs", duplicate.stderr)

    def test_partial_submission_is_cancelled(self):
        self.scheduler()
        self.env["FAKE_FAIL"] = "103"
        result = self.run_launcher(check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("simulated rejection", result.stderr)
        events = [json.loads(line) for line in self.events.read_text().splitlines()]
        self.assertIn(["scancel", ["101", "102"]], events)

    def test_bad_resource_requests_rejected_before_submission(self):
        self.settings["helixer"]["cpus_per_task"] = 1
        self.spec.write_text(json.dumps(self.settings))
        result = self.run_launcher(check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(">= pipe.config THREADS", result.stderr)
        self.assertFalse(Path(str(self.output) + ".slurm").exists())

    def test_slurm_gpu_mask_preserved_direct_and_sif(self):
        conda = self.folder / "etc/profile.d/conda.sh"
        conda.parent.mkdir(parents=True)
        conda.write_text('conda() { export CUDA_VISIBLE_DEVICES=99; }\n')
        program = self.bin / "Helixer.py"
        program.write_text('#!/bin/bash\nprintf "MASK=%s CONTAINER=%s\\n" "$CUDA_VISIBLE_DEVICES" '
                           '"${APPTAINERENV_CUDA_VISIBLE_DEVICES:-}"\n')
        program.chmod(0o755)
        env = dict(self.env, SLURM_JOB_ID="123", CUDA_VISIBLE_DEVICES="GPU-assigned-by-slurm",
                   HELIXER_GPU="0", GPU_MIN_FREE_MB="50000", HELIXER_MODE="direct",
                   HELIXER_EXEC=str(program), HELIXER_CONDA_ENV=str(self.folder),
                   HELIXER_CONDA_ROOT=str(self.folder))
        command = ["bash", str(ROOT / "scripts/helixer.sh"), str(self.genome), str(self.folder / "out.gff")]
        result = subprocess.run(command, env=env, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("MASK=GPU-assigned-by-slurm CONTAINER=GPU-assigned-by-slurm", result.stdout)
        # In container mode, check the explicit environment forwarding even if
        # the login shell had a conflicting APPTAINERENV_* value.
        env.update(HELIXER_MODE="sif", CONTAINER_RUNTIME=str(program), HELIXER_SIF=str(self.genome),
                   APPTAINERENV_CUDA_VISIBLE_DEVICES="99")
        result = subprocess.run(command, env=env, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("MASK=GPU-assigned-by-slurm CONTAINER=GPU-assigned-by-slurm", result.stdout)
        env["CUDA_VISIBLE_DEVICES"] = ""
        result = subprocess.run(command, env=env, text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("did not expose a GPU", result.stderr)

    def test_direct_helixer_prepends_conda_library_path(self):
        conda = self.folder / "etc/profile.d/conda.sh"
        conda.parent.mkdir(parents=True)
        conda.write_text("conda() { return 0; }\n")
        env_lib = self.folder / "helixer-env/lib"
        env_lib.mkdir(parents=True)
        program = self.bin / "Helixer.py"
        program.write_text("#!/bin/bash\nprintf '%s\\n' \"$LD_LIBRARY_PATH\"\n")
        program.chmod(0o755)
        env = dict(self.env, HELIXER_MODE="direct", HELIXER_EXEC=str(program),
                   HELIXER_CONDA_ENV=str(self.folder / "helixer-env"),
                   HELIXER_CONDA_ROOT=str(self.folder),
                   LD_LIBRARY_PATH="/site/lib")
        result = subprocess.run(
            ["bash", str(ROOT / "scripts/helixer.sh"), str(self.genome), str(self.folder / "out.gff")],
            env=env, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout.strip(), f"{env_lib}:/site/lib")

    def phase(self, first, last, rerun="", check=True):
        script = '''
set -euo pipefail
source "$1/pipeline/log.sh"
source "$1/pipeline/resume.sh"
OUT_DIR=$2
phase_first=$3 phase_last=$4 RERUN_FROM=$5
RESUME=true DRY_RUN=false RUN_HELIXER=true RUN_LIFTOFF=true RUN_RESISTIFY=true
CONDA_ENV=env THREADS=2 SLOP_BP=5 HELIXER_MODE=direct HELIXER_CONDA_ENV=helixer
HELIXER_EXTRA_ARGS='' HELIXER_LINEAGE=land_plant LIFTOFF_CONDA_ENV=env RESISTIFY_CONDA_ENV=env
mkdir -p "$OUT_DIR/logs/resume"
times=$OUT_DIR/times run_id=test
stage_files() { sources=("$OUT_DIR/input"); outputs=("$OUT_DIR/$1.result"); }
task() { echo "$stage" >> "$OUT_DIR/executed"; cp "$OUT_DIR/input" "$OUT_DIR/$stage.result"; }
for stage in "${stages[@]}"; do run_stage "$stage" task; done
'''
        result = subprocess.run(["bash", "-c", script, "test", str(ROOT), str(self.folder),
                                 str(first), str(last), rerun], text=True, capture_output=True)
        if check:
            self.assertEqual(result.returncode, 0, result.stderr + result.stdout)
        return result

    def test_phase_boundaries_and_rerun(self):
        (self.folder / "input").write_text("stable input")
        self.phase(1, 6)
        self.assertEqual((self.folder / "executed").read_text().splitlines(),
                         ["step" + str(i) for i in range(1, 7)])
        self.phase(7, 7)
        self.assertEqual((self.folder / "executed").read_text().splitlines()[-1], "helixer")
        self.phase(8, 10)
        expected = ["step" + str(i) for i in range(1, 7)] + ["helixer", "liftoff", "resistify", "validation"]
        self.assertEqual((self.folder / "executed").read_text().splitlines(), expected)
        # Pass the same requested restart point to all jobs. Only the owning
        # phase may force that stage and invalidate downstream markers.
        self.phase(1, 6, "step9")
        self.phase(7, 7, "step9")
        self.phase(8, 10, "step9")
        self.assertEqual((self.folder / "executed").read_text().splitlines(),
                         expected + ["resistify", "validation"])

    def test_changed_prerequisite_fails_without_running_in_wrong_phase(self):
        (self.folder / "input").write_text("first")
        self.phase(1, 6)
        (self.folder / "input").write_text("changed")
        result = self.phase(7, 7, check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("resubmit the full Slurm chain", result.stdout)
        self.assertEqual(len((self.folder / "executed").read_text().splitlines()), 6)

    def test_real_entry_point_three_workers_and_final_cleanup(self):
        # Run the real launcher, initialization, locks, resume and timing logic.
        # Replace only biological commands/stage bodies with tiny stand-ins.
        package = self.folder / "package"
        package.mkdir()
        for name in ("pipeline", "scripts", "data"):
            shutil.copytree(ROOT / name, package / name)
        for name in ("nlr_capture.sh", "VERSION", "nlgs3.py"):
            shutil.copyfile(ROOT / name, package / name)
        modules = {
            "step1_gffread.sh": 'run_gffread() { printf ">tx1\\nMA\\n" > "$PEP_FILE"; }',
            "step2_nlr_annotator.sh": 'run_nlr_annotator() { mkdir -p "$(dirname "$NLR_GFF_FILE")"; '
                'touch "$NLR_GFF_FILE" "$NLR_BED_FILE" "$NLR_SLOP_BED_FILE"; }',
            "step3_nlgenome_sweeper.sh": 'run_nlgenome_sweeper() { mkdir -p "$(dirname "$NLG_RAW_BED")"; '
                'touch "$NLG_RAW_BED" "$NLG_FINAL_BED"; }',
            "step4_nhmmer.sh": 'run_nhmmer() { mkdir -p "$NHMMER_OUTDIR"; echo bed > "$NHMMER_FINAL_BED"; }',
            "step5_merge_bed.sh": 'merge_bed_regions() { mkdir -p "$MERGE_DIR"; echo bed > "$MERGED_BED_FILE"; }',
            "step6_extract_fasta.sh": 'extract_region_fasta() { cp "$GENOME_FILE_first" "$MERGED_FASTA_FILE"; }',
            "step8_liftoff.sh": 'run_liftoff() { echo gff > "$LIFTOFF_GFF"; echo pep > "$LIFTOFF_PEP"; }',
            "step9_resistify.sh": 'run_resistify() { mkdir -p "$OUT_DIR/final"; '
                'for name in combined_nlr.gff combined_nlr.pep origin_nlr.gff helixer_add_nlr.gff '
                'results.tsv motifs.tsv nbarc.fasta; do echo result > "$OUT_DIR/final/$name"; done; }',
        }
        for name, body in modules.items():
            (package / "pipeline" / name).write_text("#!/bin/bash\n" + body + "\n")
        (package / "scripts/clean_nlgs3_intermediates.sh").write_text("#!/bin/bash\nexit 0\n")
        (package / "scripts/qc.py").write_text('''import sys
from pathlib import Path
mode, dest = sys.argv[1:3]
dest=Path(dest)
(dest/'qc').mkdir(exist_ok=True)
if mode == 'input':
    (dest/'qc/annotation.gff').write_text('annotation')
else:
    for name in ['summary.tsv', 'qc/final_validation.tsv', 'qc/overlaps.tsv',
                 'qc/protein_filter_summary.tsv', 'qc/excluded_genes.tsv']:
        (dest/name).write_text('ok')
''')
        conda = self.folder / "conda"
        activation = conda / "etc/profile.d/conda.sh"
        activation.parent.mkdir(parents=True)
        activation.write_text("conda() { return 0; }\n")
        (conda / "bin").mkdir()
        tool_bodies = {"java": "exit 0", "bedtools": "exit 0", "gffread": "exit 0",
                       "seqkit": 'cat "${@: -1}"', "samtools": 'echo index > "$2.fai"'}
        for name, body in tool_bodies.items():
            path = self.bin / name
            path.write_text("#!/bin/bash\n" + body + "\n")
            path.chmod(0o755)
        (self.bin / "python").symlink_to(sys.executable)
        conda_tool = conda / "bin/conda"
        conda_tool.write_text("#!/bin/bash\necho '[]'\n")
        conda_tool.chmod(0o755)
        program = self.bin / "Helixer.py"
        program.write_text('#!/bin/bash\nwhile (( $# )); do if [[ $1 == --gff-output-path ]]; '
                           'then echo helixer > "$2"; exit 0; fi; shift; done; exit 1\n')
        program.chmod(0o755)
        annotation = self.folder / "input.gff"
        annotation.write_text("annotation\n")
        annotator = self.folder / "annotator"
        annotator.mkdir()
        for name in ("NLR-Annotator-v2.1b.jar", "mot.txt", "store.txt"):
            (annotator / name).touch()
        config = self.folder / "worker.config"
        values = dict(PIPELINE_ROOT=package, THREADS=1, SLOP_BP=5, CONDA_ROOT=conda,
                      CONDA_ENV=self.folder, LIFTOFF_CONDA_ENV=self.folder,
                      RESISTIFY_CONDA_ENV=self.folder, ANNOTATOR_DIR=annotator,
                      HELIXER_MODE="direct", HELIXER_EXEC=program,
                      HELIXER_GPU="0", MONITOR_RESOURCES="false")
        config.write_text("".join(f"{k}={shlex.quote(str(v))}\n" for k, v in values.items()))
        command = ["bash", str(package / "nlr_capture.sh"), "--config", str(config),
                   "--genome", str(self.genome), "--gff", str(annotation), "--out", str(self.output)]
        env = dict(self.env, SLURM_JOB_ID="123", SLURM_CPUS_PER_TASK="1", CUDA_VISIBLE_DEVICES="2")
        for index, phase in enumerate(("prepare", "helixer", "finish")):
            env["NLR_CAPTURE_SLURM_PHASE"] = phase
            result = subprocess.run(command + (["--resume"] if index else []), env=env,
                                    cwd=self.folder, text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, phase + result.stdout + result.stderr)
            self.assertEqual((self.output / "tmp.fa").exists(), phase != "finish")
            markers = list((self.output / "logs/resume").glob("*.done"))
            self.assertEqual(len(markers), (6, 7, 10)[index])
        times = (self.output / "logs/stage_times.tsv").read_text().splitlines()
        self.assertEqual(len(times), 11)
        self.assertTrue(all(line.split("\t")[2] == "DONE" for line in times[1:]))
        self.assertTrue((self.output / "summary.tsv").is_file())
