#!/usr/bin/env python3
"""Submit three dependent jobs without duplicating NLR-Capture stage code."""
import argparse
import datetime
import fcntl
import getpass
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
PHASES = ("prepare", "helixer", "finish")


def fail(message):
    raise ValueError(message)


def configuration(path):
    # pipe.config is already a Bash configuration in the standard launcher.
    # Pass paths as positional arguments, never interpolate them into shell code.
    result = subprocess.run(
        ["bash", "-ec", 'export PIPELINE_ROOT="$2"; source "$1" >&2; '
         'printf "%s\\0" "${PIPELINE_ROOT}" "${THREADS:-}"',
         "read-config", str(path), str(ROOT)], capture_output=True, text=True,
    )
    if result.returncode:
        fail("Could not load pipe.config: " + result.stderr.strip())
    values = result.stdout.split("\0")
    if len(values) != 3:
        fail("Unexpected output while reading pipe.config")
    package, threads, _ = values
    if Path(package).resolve() != ROOT:
        fail("Configuration belongs to another release; regenerate it with this package's set.py")
    if not re.fullmatch(r"[1-9][0-9]*", threads):
        fail("THREADS in pipe.config must be a positive integer")
    return int(threads)


def resources(path, threads):
    spec = json.loads(path.read_text())
    if not isinstance(spec, dict):
        fail("Slurm JSON must contain an object")
    unknown = set(spec) - {"account", "qos", *PHASES}
    if unknown:
        fail("Unknown Slurm configuration keys: " + ", ".join(sorted(unknown)))
    for name in ("account", "qos"):
        value = spec.get(name, "")
        if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9_.:@/+-]*", value):
            fail("Invalid " + name)
    for phase in PHASES:
        settings = spec.get(phase)
        if not isinstance(settings, dict):
            fail("Missing Slurm settings for " + phase)
        allowed = {"partition", "mem", "time", "cpus_per_task", "constraint"}
        if phase == "helixer":
            allowed.add("gres")
        if set(settings) - allowed:
            fail("Unknown resource key for " + phase)
        for key in ("partition", "mem", "time"):
            value = settings.get(key, "")
            if not isinstance(value, str) or not value or value.startswith("YOUR_") or re.search(r"\s", value):
                fail(f"Set {phase}.{key} in {path}")
        if not re.fullmatch(r"[1-9][0-9]*[KMGTkmgt]?", settings["mem"]):
            fail(phase + ".mem must be a positive Slurm memory value, e.g. 64G")
        if not re.fullmatch(r"(?:[0-9]+-)?[0-9]+(?::[0-9]{1,2}){0,2}", settings["time"]):
            fail(phase + ".time must be a Slurm time limit, e.g. 24:00:00")
        cpus = settings.setdefault("cpus_per_task", threads)
        if type(cpus) is not int or cpus < threads:
            fail(f"{phase}.cpus_per_task must be an integer >= pipe.config THREADS ({threads})")
        if "constraint" in settings and (not isinstance(settings["constraint"], str) or
                                         "\n" in settings["constraint"]):
            fail("Invalid constraint for " + phase)
        if phase == "helixer":
            gres = settings.get("gres", "")
            if not isinstance(gres, str) or not re.fullmatch(r"gpu(?::[A-Za-z0-9_.-]+)?:[1-9][0-9]*", gres):
                fail("helixer.gres must request GPU(s), e.g. gpu:1 or gpu:a100:1")
    return spec


def pipeline_args(args, config, resume):
    result = ["--config", str(config), "--genome", str(args.genome), "--out", str(args.out)]
    for option in ("gff", "pep"):
        if getattr(args, option):
            result += ["--" + option, str(getattr(args, option))]
    if resume:
        result.append("--resume")
    if args.rerun_from:
        result += ["--rerun-from", args.rerun_from]
    return result


def worker(phase, args, config):
    command = ["bash", str(ROOT / "nlr_capture.sh")]
    command += pipeline_args(args, config, args.resume or phase != "prepare")
    return ("#!/bin/bash\nset -euo pipefail\n"
            f"export NLR_CAPTURE_SLURM_PHASE={phase}\n"
            "unset LOG_FILE\n"  # never append to a caller's pipeline log
            "exec " + shlex.join(command) + "\n")


def sbatch_command(phase, args, spec, directory, dependency):
    settings = spec[phase]
    sample = re.sub(r"[^A-Za-z0-9_.-]", "_", args.out.name)[:60]
    command = ["sbatch", "--parsable", "--nodes=1", "--ntasks=1", "--no-requeue",
               "--kill-on-invalid-dep=yes", "--export=ALL", f"--chdir={ROOT}",
               f"--job-name=nlrc_{sample}_{phase}",
               f"--partition={settings['partition']}",
               f"--cpus-per-task={settings['cpus_per_task']}",
               f"--mem={settings['mem']}", f"--time={settings['time']}",
               f"--output={directory / (phase + '_%j.out')}",
               f"--error={directory / (phase + '_%j.err')}"]
    for key in ("account", "qos"):
        if spec.get(key):
            command.append(f"--{key}={spec[key]}")
    if settings.get("constraint"):
        command.append("--constraint=" + settings["constraint"])
    command.append("--gres=" + (settings["gres"] if phase == "helixer" else "none"))
    if dependency:
        command.append("--dependency=afterok:" + dependency)
    command.append(str(directory / (phase + ".sbatch")))
    return command


def check_existing_jobs(base):
    ids = set()
    for manifest in base.glob("*/jobs.tsv"):
        for line in manifest.read_text().splitlines()[1:]:
            columns = line.split("\t")
            if len(columns) >= 2 and columns[1].isdigit():
                ids.add(columns[1])
    if not ids:
        return
    queue = subprocess.run(["squeue", "--noheader", "--user", getpass.getuser(), "--format=%A"],
                           capture_output=True, text=True)
    if queue.returncode:
        fail("Cannot check existing submissions: " + queue.stderr.strip())
    active = ids.intersection(queue.stdout.split())
    if active:
        fail("This output has queued/running jobs: " + ", ".join(sorted(active)) +
             ". Wait for completion or cancel the full chain before resubmitting.")


def submit(args, spec):
    for tool in ("sbatch", "squeue", "scancel"):
        if not shutil.which(tool):
            fail(tool + " is unavailable; submit on the cluster login node")
    # Keep scheduler files OUTSIDE the analysis output: the standard launcher
    # deliberately refuses a nonempty output directory without matching identity.
    base = Path(str(args.out) + ".slurm")
    base.mkdir(parents=True, exist_ok=True)
    with (base / ".submit.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            fail("Another submission for this output is in progress")
        check_existing_jobs(base)
        stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ-")
        directory = Path(tempfile.mkdtemp(prefix=stamp, dir=base))
        config = directory / "pipe.config"
        shutil.copyfile(args.config, config)
        config.chmod(0o444)
        (directory / "slurm.json").write_text(json.dumps(spec, indent=2) + "\n")
        (directory / "VERSION").write_text((ROOT / "VERSION").read_text())
        for phase in PHASES:
            (directory / (phase + ".sbatch")).write_text(worker(phase, args, config))
        jobs = []
        # Explicit flags above define resources; do not inherit SBATCH_* flags
        # such as a login shell's array or GPU request into this chain.
        env = {key: value for key, value in os.environ.items() if not key.startswith("SBATCH_")}
        try:
            with (directory / "jobs.tsv").open("w") as manifest:
                manifest.write("phase\tjob_id\tdepends_on\tpartition\tcpus\tmem\ttime\n")
                manifest.flush()
                dependency = ""
                for phase in PHASES:
                    command = sbatch_command(phase, args, spec, directory, dependency)
                    result = subprocess.run(command, env=env, capture_output=True, text=True)
                    if result.returncode:
                        fail(f"sbatch {phase} failed: {result.stderr.strip()}")
                    job_id = result.stdout.strip().split(";")[0]
                    if not job_id.isdigit():
                        fail("Unexpected sbatch reply: " + result.stdout.strip())
                    jobs.append(job_id)
                    settings = spec[phase]
                    manifest.write(f"{phase}\t{job_id}\t{dependency}\t{settings['partition']}\t"
                                   f"{settings['cpus_per_task']}\t{settings['mem']}\t{settings['time']}\n")
                    manifest.flush()
                    print(f"Submitted {phase}: {job_id}", flush=True)
                    dependency = job_id
        except (Exception, KeyboardInterrupt):
            if jobs:
                cancellation = subprocess.run(["scancel", *jobs], capture_output=True, text=True)
                if cancellation.returncode:
                    print("Could not cancel submitted jobs; run scancel " + " ".join(jobs) +
                          ": " + cancellation.stderr.strip(), file=sys.stderr)
                else:
                    print("Cancelled this incomplete submission: " + " ".join(jobs), file=sys.stderr)
            raise
    print("Submission files: " + str(directory))
    print("Queue: squeue -j " + ",".join(jobs))
    print("Cancel chain: scancel " + " ".join(jobs))
    print("Accounting: sacct -j " + ",".join(jobs) +
          " --format=JobID,JobName,State,Elapsed,TotalCPU,MaxRSS,ExitCode")


def main():
    parser = argparse.ArgumentParser(
        description="Submit NLR-Capture v1.1 as CPU prepare -> GPU Helixer -> CPU finish jobs.")
    parser.add_argument("--genome", required=True, type=Path)
    parser.add_argument("--gff", type=Path)
    parser.add_argument("--pep", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--config", type=Path, default=ROOT / "pipe.config")
    parser.add_argument("--slurm-config", type=Path, default=ROOT / "slurm.json")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--rerun-from", choices=["step" + str(i) for i in range(1, 11)])
    parser.add_argument("--dry-run", action="store_true", help="Print jobs without submitting or writing files")
    args = parser.parse_args()
    if args.pep and not args.gff:
        fail("--pep requires --gff")
    args.resume = args.resume or bool(args.rerun_from)
    for name in ("config", "slurm_config", "genome", "gff", "pep"):
        value = getattr(args, name)
        if value:
            value = value.expanduser().resolve()
            if not value.is_file():
                fail(f"{name} file not found: {value}")
            setattr(args, name, value)
    args.out = args.out.expanduser().resolve()
    for name in ("config", "slurm_config", "genome", "gff", "pep"):
        path = getattr(args, name)
        if path and (args.out == path or args.out in path.parents):
            fail("Keep inputs/configuration outside the output directory")
    if args.out.exists():
        if not args.out.is_dir():
            fail("--out must be a directory path")
        if any(args.out.iterdir()):
            marker = args.out / "logs/nlr_capture_v1.1.run"
            identity = "\n".join(str(p) if p else "" for p in (args.genome, args.gff, args.pep)) + "\n"
            expected = hashlib.sha256(identity.encode()).hexdigest() + "  -"
            if not args.resume or not marker.is_file() or marker.read_text().strip() != expected:
                fail("Use a new output directory, or --resume for matching NLR-Capture v1.1 inputs")
    threads = configuration(args.config)
    spec = resources(args.slurm_config, threads)
    if args.dry_run:
        directory = Path(str(args.out) + ".slurm") / "PREVIEW"
        for i, phase in enumerate(PHASES):
            dependency = "" if i == 0 else "<" + PHASES[i - 1] + "_job_id>"
            print(shlex.join(sbatch_command(phase, args, spec, directory, dependency)))
            print(worker(phase, args, directory / "pipe.config"), end="")
        print("Preview only; no directories created or jobs submitted.")
    else:
        submit(args, spec)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError) as error:
        print("ERROR: " + str(error), file=sys.stderr)
        sys.exit(2)
