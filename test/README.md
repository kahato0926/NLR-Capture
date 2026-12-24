# Chr5 test input

This directory contains a small real-data test for the pipeline:

```text
TAIR12_ColCC_chr5.fa    Arabidopsis Chr5 genome
TAIR12_chr5.cleaned.gff Default Chr5 annotation with CDS
TAIR12_chr5.gff         Original annotation for comparison
```

Run after creating `pipe.config`:

```bash
cd ..
bash test/run_test.sh
```

The default output directory is `test/output`. Override it with `OUT_DIR`:

```bash
OUT_DIR=/path/to/test_output bash test/run_test.sh
```

Use either configured Helixer mode. The full test may use several GB.
For checks without GPU analysis, run `bash test/run_smoke_test.sh` from the
package root. It checks shell syntax, unit tests and the cleaned input counts.

On a Slurm cluster, submit this example with `nlr_capture_slurm.sh` as described
in the [Slurm guide](../docs/slurm.md#preview-and-submit). The smoke test includes
mock scheduler and worker-phase tests; it does not require Slurm or a GPU.
