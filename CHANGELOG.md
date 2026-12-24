# NLR-Capture v1.1

- Add a Slurm launcher with CPU/GPU/CPU dependencies, scheduler resource
  configuration, submission snapshots and shared stage execution/resume logic.
- Preserve Slurm GPU assignments in direct and SIF Helixer execution.

- Project name is NLR-Capture, release version v1.1.
- Direct and SIF installation use separate, documented setup steps. Helixer
  Direct installation is handled by `scripts/install_helixer.sh`.
- The chromosome 5 test uses `TAIR12_chr5.cleaned.gff`.
- Pipeline runs include input validation, protein filtering, final QC,
  resource monitoring, stage timing and verified resume support.
- Generate configuration with `set.py` after preparing the selected mode.
  External annotator assets, container images and models are not bundled.
