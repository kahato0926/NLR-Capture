# Operations and QC

## Install or reuse

Create the main Conda environment from `envs/nlr_capture.yml`. For a local
checkout of NLR-Annotator use `--annotator-dir /absolute/path` with `set.py`.
The setup checks
the jar and two assets against `config/annotator.sha256`. A mismatch should
be investigated rather than bypassed by changing the reference hashes.
Supply `--helixer-conda-env /absolute/path` to reuse a direct installation.
If a dependency is missing from an existing environment, repair it separately.
Use `--pip-index-url` to select a pip mirror for a new direct installation.
Conda and Cargo mirror configuration is site-specific; no global settings are edited.

An existing `nlr_pipeline` environment can be renamed while inactive with
`conda rename -n nlr_pipeline nlr_capture`. Regenerate `pipe.config` from the
NLR-Capture directory after the rename.

For SIF mode, download an image with `singularity pull` or `apptainer pull`,
then download the `land_plant` model inside the image. For Direct mode, use
`scripts/install_helixer.sh` to create the separate Helixer environment.

## Plan and resume

Set `ROOT` to the installed directory. The array keeps the inputs unchanged
across commands. The third command below actually runs the planned stages.

```bash
ROOT=/path/to/NLR-Capture
run=(bash "$ROOT/nlr_capture.sh" --genome /data/species.fa --gff /data/species.gff3 --out /results/species)
"${run[@]}" --resume --dry-run
"${run[@]}" --rerun-from step9 --dry-run
"${run[@]}" --rerun-from step9
```

| Stage | Task |
| --- | --- |
| step1 | Translate original annotation or import proteins |
| step2–step4 | NLR-Annotator, NLGS3, nhmmer |
| step5–step6 | Merge intervals, extract sequences |
| step7–step8 | Helixer, Liftoff and translation |
| step9 | Filter proteins, classify, subtract intervals and merge |
| step10 | Validate and summarize |

Signatures include stage files, key parameters and output checksums. Missing
or mismatched markers invalidate later stages. Checksums require reading files,
even in a preview. Preview does not validate input biology or run tools. The
launcher still checks inputs and rebuilds the FASTA index on a real resume.
Use a new output directory after changing external environments or the sample:
not every library, executable or container-internal model can be fingerprinted.
Before forcing a rerun, archive results that must be retained. A rerun replaces
the selected outputs. Do not manually remove intermediate files needed to resume.

## Resource monitoring

Pass `--monitor-resources --monitor-interval 30` to `set.py`. Logs are named
`logs/resources-<run_id>.tsv`. GPU rows show device-wide usage, not just this
task. A short run may finish before its first sample. Free-memory waiting is off
by default. Set `--helixer-gpu 0 --gpu-min-free-mb 12000 --gpu-wait-timeout 3600`
to poll for that threshold before Step7. Waiting does not reserve GPU memory.

`logs/stage_times.tsv` appends one row per completed, failed or skipped stage.
Timestamps are Unix seconds. Sum elapsed seconds for DONE and FAILED rows to
estimate cumulative stage time. This excludes launcher preparation and is not
parallel wall time. `logs/cumulative_times.tsv` totals these times and failed
attempts by stage. When monitoring is enabled `logs/resource_summary-*.tsv`
reports sampled process CPU and RSS peaks. Process CPU is the sum of `ps`
lifetime averages and can exceed 100% on multiple cores. The monitor excludes
its own subprocesses. The launcher saves the configuration,
pipeline version and main environment package list in `logs/` for each run.
Hard kills may interrupt logging.

## Validation

Genome DNA must use IUPAC bases and unique nonempty FASTA IDs. GFF3 is checked
for column count, strand, coordinates, IDs and parent references. Empty lines
and embedded FASTA after `##FASTA` are excluded from `qc/annotation.gff`.
`--pep` supplies original proteins with matching transcript IDs; it does not
replace CDS coordinates needed to reconstruct final proteins.

For annotated runs, Step10 checks unique gene IDs, transcript/protein ID
agreement, allowed amino acids, retranslation by gffread and origin/add overlap.
Within-source overlaps are reported, not rejected. Genome-only runs check
filter accounting and report Resistify hits, not combined gene counts. Read
`summary.tsv` together with `qc/final_validation.tsv` and the completion log.
