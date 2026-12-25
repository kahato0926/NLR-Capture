# NLR-Capture v1.1 on Slurm

The Slurm entry point schedules the current NLR-Capture workflow. It uses the
same biological stage functions and outputs as `nlr_capture.sh`; it does not
use the old `tt2`/`tt3` generated command templates.

| Phase | Steps | Allocation |
| --- | --- | --- |
| `prepare` | 1–6: annotation translation, NLR-Annotator, NLGS3, nhmmer, interval merge and sequence extraction | One CPU node |
| `helixer` | 7: Helixer prediction | One GPU node |
| `finish` | 8–10: Liftoff, protein filtering, nonoverlap selection, Resistify, merging and final QC | One CPU node |

All three jobs are submitted from the login node with `afterok` dependencies.
A failed or cancelled prerequisite prevents the next phase from running.
`--kill-on-invalid-dep=yes` asks Slurm to cancel dependents with unsatisfiable
dependencies. CPU jobs request `--gres=none`, and GPU resources are released
when the Helixer job exits. The package remains version **v1.1**.

## Install and configure

Follow the main [README](../README.md) to install dependencies and generate
`pipe.config`. Both direct Helixer (in its separate Conda environment) and SIF
execution are supported. No environments on the submission machine are renamed
or migrated by these scripts.

The package, Conda environments, annotation assets, Helixer model/image, inputs
and output parent directory must be accessible at the same absolute paths from
all allocated nodes. Prepare the model before submitting; do not depend on
internet access from a compute node. `--out` holds shared intermediate files
between phases, so it must not be on a node's private scratch disk.

Activate `nlr_capture` for setup. Omit `--helixer-gpu` when running `set.py` for
Slurm. Do not use `--full-check` on a login node without a GPU allocation; run
the Helixer check or the bundled example inside the appropriate allocation.
The Slurm submitter itself needs Bash, Python 3, `sbatch`, `squeue` and
`scancel`; biological tools run in their configured environments on the nodes.
Load site-required container/CUDA modules as instructed by your cluster before
submission so their environment is exported to the jobs.

The source checkout is shared by the jobs. Keep it and input files unchanged
until the chain finishes. Configuration files are snapshotted per submission;
the entire source checkout, environments and model files are not copied.

## Set cluster resources

```bash
cp /path/to/NLR-Capture/config/slurm.json.example /path/to/NLR-Capture/slurm.json
vi /path/to/NLR-Capture/slurm.json
```

JSON does not allow comments or trailing commas. Replace every `YOUR_*`
partition placeholder. Empty account/QOS values use the cluster defaults.

| Field | Meaning |
| --- | --- |
| `account`, `qos` | Optional global Slurm account and QOS |
| `prepare`, `helixer`, `finish` | Resource objects for the three jobs |
| `partition` | CPU or GPU partition name on your cluster |
| `mem` | Total memory per node, e.g. `64G` |
| `time` | Job time limit, e.g. `24:00:00` or `2-00:00:00` |
| `gres` | Required for Helixer, e.g. `gpu:1` or `gpu:a100:1` |
| `cpus_per_task` | Optional per-phase integer; defaults to `THREADS` from `pipe.config` |
| `constraint` | Optional per-phase Slurm node feature expression |

Each job uses one node and one task. CPU allocation must be at least
`THREADS` in **every** phase; the pipeline keeps that thread setting across
jobs so stage signatures stay consistent. These are multithreaded jobs, not
MPI jobs. Do not request multiple tasks or nodes to accelerate a single genome.
Memory and time values in the template are starting examples; tune them using
your genome, annotation and cluster limits. Requests are passed to Slurm without
silently lowering memory. Host RAM (`mem`) does not specify GPU VRAM.

The Helixer wrapper preserves the `CUDA_VISIBLE_DEVICES` mask supplied by
Slurm, including GPU/MIG UUIDs, in direct and SIF modes. Any `HELIXER_GPU`
from local configuration is ignored inside Slurm, and the local host-index GPU
free-memory polling is disabled. Do not manually set GPU 0/1 in batch scripts.
Request the correct GPU type/count through `gres` and the partition instead.
GPU isolation and exclusive/shared GPU policy remain controlled by the cluster.

In direct mode, the wrapper also prepends `HELIXER_CONDA_ENV/lib` to
`LD_LIBRARY_PATH` after activating the Helixer environment. This lets Conda's
`libstdc++.so.6` satisfy the ABI required by libraries such as
`libicui18n.so`, while keeping the override local to Helixer. SIF mode does
not modify the host library path.

## Preview and submit

Commands can run from any directory. Paths with spaces are supported. Input
requirements match the current pipeline: genome FASTA, optional uncompressed
GFF3 with CDS, and optional external proteins (`--pep` requires `--gff`).

```bash
ROOT=/path/to/NLR-Capture
run=(bash "$ROOT/nlr_capture_slurm.sh"
  --config "$ROOT/pipe.config"
  --slurm-config "$ROOT/slurm.json"
  --genome /data/species/genome.fa
  --gff /data/species/annotation.gff3
  --out /data/results/species)

"${run[@]}" --dry-run
"${run[@]}"
```

If omitted, `--config` and `--slurm-config` default to `pipe.config` and
`slurm.json` in the package directory. Genome-only mode omits `--gff`.
`--dry-run` prints scheduler commands and worker scripts only: it does not
query the queue, submit jobs, write directories or run biological validation.
It is a submission preview, not the local pipeline's detailed stage reuse plan.

For the bundled chromosome 5 example, use a fresh shared output directory:

```bash
bash /path/to/NLR-Capture/nlr_capture_slurm.sh \
  --genome /path/to/NLR-Capture/test/TAIR12_ColCC_chr5.fa \
  --gff /path/to/NLR-Capture/test/TAIR12_chr5.cleaned.gff \
  --out /shared/results/nlr_capture_chr5
```

One invocation submits one genome. For multiple species, use a separate output
directory per species and respect your site's submission limits. Job arrays,
automatic per-species resource estimation and automatic retry are not included.

## Logs, time and accounting

The submitter prints the three job IDs and the commands to inspect or cancel
them. Each submission is saved outside the analysis output, for example:

```text
/data/results/species/                 Standard pipeline output
  logs/pipeline.log
  logs/stage_times.tsv
  logs/cumulative_times.tsv
  logs/resources-*.tsv                If monitoring is configured
  final/                             Annotated-run deliverables
/data/results/species.slurm/<submission>/
  pipe.config                        Read-only configuration snapshot
  slurm.json                         Resources used for this submission
  VERSION
  jobs.tsv                           Phase, job ID, dependency and resources
  prepare.sbatch
  helixer.sbatch
  finish.sbatch
  prepare_<jobid>.out / .err          Scheduler stdout/stderr, similarly for other phases
```

The submission directory has a UTC timestamp and a unique suffix. It is kept
outside `--out` so preparing scheduler files cannot make a new analysis output
directory look like an existing run. Each phase appends normal pipeline stage
timings to the same output directory. Only stages owned by that phase are timed;
verified upstream prerequisites are not recorded as repeated stage execution.
The normalized genome is retained for the next phase and removed after the
final phase completes.

```bash
squeue -j PREPARE_ID,HELIXER_ID,FINISH_ID
sacct -j PREPARE_ID,HELIXER_ID,FINISH_ID \
  --format=JobID,JobName,State,Elapsed,TotalCPU,MaxRSS,ExitCode
tail -f /data/results/species/logs/pipeline.log
```

Replace the example job IDs with the printed numeric IDs. `sacct` reports
Slurm accounting when enabled by the site; `MaxRSS` may appear on batch/step
rows. Queue wait is not part of stage runtime. GPU accounting depends on the
site's GPU telemetry configuration. Pipeline resource monitoring still uses
device-wide GPU measurements, so it is not a substitute for job GPU accounting.

## Resume and rerun

When resubmitting, use the same genome, annotation/proteins and output directory:

```bash
"${run[@]}" --resume --dry-run
"${run[@]}" --resume
"${run[@]}" --rerun-from step7
```

`--resume` submits another three-job chain. Each phase reuses outputs with
matching stage signatures and checksums. `--rerun-from stepN` supports the same
`step1` through `step10` numbering as the local entry point; only the owning
phase forces the chosen stage. A later phase refuses to execute if an upstream
marker/output is missing or changed, rather than running that stage using the
wrong allocation. Resubmit the full chain with `--resume` after investigating.

Wait for the existing chain to finish or cancel **all three jobs** before
resubmitting. The submitter checks its recorded jobs in `squeue` to reject
duplicate active chains for the same output. The standard pipeline also locks
the output while each phase is running. Do not manually run worker scripts or
delete the submission records to bypass these checks.

```bash
scancel PREPARE_ID HELIXER_ID FINISH_ID
```

If submission fails partway through, the submitter attempts to cancel the jobs
it has just submitted and reports any cancellation failure. Existing output
from a job that already started is kept; inspect it and use `--resume`.
Slurm auto-requeue is disabled for these jobs. After timeout, node failure or
cancellation, resubmit explicitly with `--resume`; an interrupted stage without
a valid completion marker will run again. Changing input data, pipeline release
or external environments requires a new output directory as in the local run.

## Verification status

`bash test/run_smoke_test.sh` runs the existing tests plus mocked scheduler tests
for dependency submission, configuration snapshots, path quoting, rollback,
duplicate detection, phase boundaries, forced reruns, changed prerequisites and
Slurm GPU-mask preservation in direct/SIF modes. This validates orchestration
without running Helixer or requiring Slurm.

Before production, submit the bundled example on your cluster. Confirm the CPU
jobs use the CPU partition, the Helixer job sees only allocated GPU(s), a failed
prerequisite prevents downstream execution, and the final QC succeeds. Site
partitions, accounts, memory limits and actual GPU access cannot be verified
by the mocked tests.
