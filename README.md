# NLR-Capture v1.1

NLR-Capture identifies plant NLR genes from a genome assembly and can add
predictions to an existing genome annotation.



## Analysis workflow

```mermaid
%%{init: {"flowchart": {"curve": "stepAfter", "nodeSpacing": 20, "rankSpacing": 35}, "themeVariables": {"fontSize": "15px"}}}%%
flowchart TB
    subgraph S1["01 · First-pass genome search and sequence clustering"]
        direction LR
        REF["Reference NB-ARC<br/>consensus proteins"] -->|TBLASTN + BLASTX filtering| LOCI["First-pass<br/>candidate loci"]
        GEN1["Target genome<br/>(FASTA)"] --> LOCI
        LOCI -->|TBLASTN + BLASTX clustering| CLUSTERS["NB-ARC sequence<br/>clusters"]
        REF --> CLUSTERS
    end

    subgraph S2["02 · Genome-wide candidate detection"]
        direction RL
        CLUSTERS2["NB-ARC sequence<br/>clusters from stage 01"] -->|TransDecoder + MUSCLE + hmmbuild| PHMM["Protein HMM"]
        PHMM -->|hmmemit| CONS["Species-specific and<br/>reference consensus proteins"]
        CONS -->|TBLASTN + BLASTX| PHITS["Protein profile<br/>hits"]
        GEN2["Target genome<br/>(FASTA)"] --> PHITS
        GEN2 -->|NLR-Annotator| MHITS["Motif-based<br/>NLR loci"]
        CLUSTERS2 -->|MAFFT| ALIGN["Aligned DNA<br/>sequences"]
        ALIGN -->|hmmbuild| DHMM["DNA HMM"]
        DHMM -->|nhmmer| DHITS["DNA profile<br/>hits"]
        GEN2 --> DHITS
    end

    subgraph S3["03 · Gene prediction and NLR classification"]
        direction LR
        MERGE["Extend flanks and<br/>merge regions"] -->|Helixer + Liftoff| PREDICT["Mapped Helixer<br/>predictions"]
        PREDICT -->|BEDTools| NONOVERLAP["Exclude overlaps<br/>with original NLRs"]
        NONOVERLAP -->|gffread + protein filtering + Resistify| ADD["Additional NLRs"]
        GFF["Original annotation<br/>(GFF3)"] -->|gffread + protein filtering| PROTEINS["Filtered original<br/>proteins"]
        PROTEINS -->|Resistify| ORIGIN["Original NLRs"]
        ORIGIN --> NONOVERLAP
        ADD --> FINAL["Final NLRs"]
        ORIGIN --> FINAL
    end

    S1 -->|NB-ARC sequence clusters| S2
    S2 -->|Protein, motif and DNA candidate loci| S3

    classDef blue fill:#FFFFFF,stroke:#4787AB,stroke-width:1.5px,color:#172B3A
    classDef orange fill:#FFFFFF,stroke:#B7792D,stroke-width:1.5px,color:#382A18
    classDef green fill:#FFFFFF,stroke:#438C6B,stroke-width:1.5px,color:#16382A
    classDef result fill:#DDF2E7,stroke:#438C6B,stroke-width:2.5px,color:#16382A
    class REF,GEN1,LOCI,CLUSTERS blue
    class CLUSTERS2,PHMM,CONS,GEN2,PHITS,MHITS,ALIGN,DHMM,DHITS orange
    class MERGE,PREDICT,NONOVERLAP,ADD,GFF,PROTEINS,ORIGIN green
    class FINAL result
    style S1 fill:#EEF6FB,stroke:#D4E5F0,color:#172B3A
    style S2 fill:#FCF6EC,stroke:#EBDCC5,color:#382A18
    style S3 fill:#EDF7F2,stroke:#D0E7DA,color:#16382A
```

## Get the code

```bash
git clone https://github.com/kahato0926/NLR-Capture.git
cd NLR-Capture
```


Below, `/path/to/package` means the directory containing `set.py` and `nlr_capture.sh`.

This package runs preprocessing and then Helixer, Liftoff and Resistify sequentially. 

Follow the configuration guide below to set up the pipeline: install common dependencies, 

prepare Helixer using either installation method, generate **`pipe.config`**, 

then run the test and analyze your data.

```mermaid
flowchart LR
    A["Main environment<br/>NLR-Annotator v2"] --> B{"Choose one Helixer route"}
    B --> S["Singularity/Apptainer<br/>SIF image + model"]
    B --> D["Conda environment<br/>Helixer + model"]
    S -->|"--helixer-mode sif"| C["set.py → pipe.config"]
    D -->|"--helixer-mode direct"| C
    C --> E["Run test → Analyze data"]

    classDef common fill:#eff6ff,stroke:#3b82f6,color:#1e3a8a;
    classDef sif fill:#ecfdf5,stroke:#10b981,color:#065f46;
    classDef direct fill:#f5f3ff,stroke:#8b5cf6,color:#5b21b6;
    class A,B,C,E common;
    class S sif;
    class D direct;
```



Software versions:

| Software | Version |
| --- | --- |
| BLAST | 2.16.0 |
| HMMER | 3.4 |
| TransDecoder | 5.7.1   |
| Liftoff      | 1.6.3   |
| Helixer      | 0.3.8 |
| Resistify    | 1.3.0   |
| NLR-Annotator | 2.1b |
| TensorFlow (direct GPU installer) | 2.15.1 |
| HelixerPost | Pinned revision in `config/versions.env` |

The main Conda environment is named `nlr_capture` and is defined in `envs/nlr_capture.yml`; Helixer runs
separately. The direct Helixer environment uses Python 3.10. Choose how to run Helixer

**The mode changes only how Helixer runs.** Both modes still need the main
`nlr_capture` environment, NLR-Annotator v2 and a trained model.

| | Conda environment (`direct`) | Singularity/Apptainer (`sif`) |
| --- | --- | --- |
| Where Helixer runs | In a separate host Conda environment with Python 3.10 | Inside a `.sif` image, using Singularity/Apptainer |
| What you prepare | Helixer, TensorFlow, HelixerPost and model using `scripts/install_helixer.sh` | Singularity/Apptainer, a SIF image and a model |
| Helixer dependencies | Installed on the server using Conda, pip and Cargo | Supplied by the image; no separate host Helixer environment |
| GPU use | Depends on the TensorFlow installation; this Quick start targets NVIDIA GPUs | The current wrapper uses `--nv` and needs the host NVIDIA driver |
| Configuration | `--helixer-mode direct`; Helixer environment path | `--helixer-mode sif`; image path |
| Use when | You already have Helixer installed or need to manage its dependencies directly | Your server has a working container runtime and compatible image |

In direct mode, NLR-Capture prepends the configured Helixer environment's
`lib/` directory to `LD_LIBRARY_PATH` for the Helixer process. This avoids a
common `libstdc++.so.6`/`libicui18n.so` ABI conflict on systems whose default
C++ runtime is older than the one in the Helixer Conda environment. The change
is limited to direct Helixer; SIF mode and the main pipeline tools keep their
existing library path.

Both routes run the same pipeline stages. Results and runtime depend on software 

versions, models, parameters and hardware, rather than the execution mode alone. 

A SIF image does not replace the host NVIDIA driver or include the whole NLR pipeline.

## Quick start

Use Linux with Bash, Git, Conda (or a Conda-backed mamba installation) and
an NVIDIA GPU with a working driver. Run GPU checks on the execution node.
Replace `/path/to/package` with the directory containing `set.py` and
`nlr_capture.sh`; run the following commands there. 

For slow downloads, configure [mirrors](#appendix-a-optional-domestic-mirrors) before installation; see also [model downloads](#appendix-c-models-and-sif-version).

### 1. Install common dependencies

```bash
cd /path/to/package
conda env create -f envs/nlr_capture.yml
conda activate nlr_capture

mkdir -p external
git clone --branch NLR-Annotator-2 --depth 1 \
  https://github.com/steuernb/NLR-Annotator.git external/NLR-Annotator
cp external/NLR-Annotator/src/{mot.txt,store.txt} external/NLR-Annotator/
```

If you have the previous `nlr_pipeline` environment, rename it while it is
inactive with `conda rename -n nlr_pipeline nlr_capture`, then regenerate
`pipe.config` with `set.py` from this NLR-Capture directory.

If already installed, activate the existing main environment, skip cloning
NLR-Annotator and use its existing directory in step 2.

The directory passed to the pipeline must contain:

```text
NLR-Annotator-v2.1b.jar
mot.txt
store.txt
```

### 2A. Run Helixer with Singularity/Apptainer (sif)

Choose **2A or 2B**, then continue to step 3. 

Prepare the SIF image and model before configuring the pipeline. The main
Conda environment includes Singularity 3.8.6. Apptainer can be used when it is
provided by the system.

```bash
singularity --version
nvidia-smi
singularity pull "$(pwd)/external/helixer.sif" \
  docker://gglyptodon/helixer-docker:helixer_v0.3.8_cuda_12.2.2-cudnn8
singularity exec external/helixer.sif fetch_helixer_models.py -l land_plant
# Check GPU access from TensorFlow inside the container.
singularity exec --nv external/helixer.sif python3 -c \
  'import tensorflow as tf; print(tf.config.list_physical_devices("GPU"))'

conda activate nlr_capture
python set.py --helixer-mode sif \
  --sif "$(pwd)/external/helixer.sif" \
  --runtime "$(command -v singularity)" \
  --full-check \
  --annotator-dir "$(pwd)/external/NLR-Annotator" \
  --helixer-gpu 0  # GPU index; for GPUs 0 and 1, use --helixer-gpu 0,1.
```

The example uses the explicit Helixer 0.3.8 image tag shown above.
In the GPU check, `--nv` makes the host NVIDIA GPU and its driver
libraries available inside the container. The Python command lists GPUs
detected by TensorFlow; confirm that the list is not empty (`[]`).

- If your server uses Apptainer, replace `singularity` with `apptainer`.
- If you already have a compatible SIF image, pass its path with `--sif` and
  skip `singularity pull`.
- Download the model using the same Linux account that will run the pipeline.

For the image tag and model downloads, see [appendix C](#appendix-c-models-and-sif-version).

### 2B. Install Helixer in a Conda environment (direct)

`scripts/install_helixer.sh` creates a separate Python 3.10 environment,
installs Helixer and HelixerPost, and downloads the plant model.
For slow Cargo downloads, set up the [Cargo mirror](#cargo--helixerpost)
before running this installer:

```bash
# Set this to the full path of your Helixer Conda environment.
# Example: "$HOME/miniconda3/envs/helixer"; adjust to your installation.
HELIXER_ENV="$HOME/.conda/envs/helixer"
# The installer builds HelixerPost with Cargo.
bash scripts/install_helixer.sh \
  --env "$HELIXER_ENV" --workdir "$(pwd)/external/helixer-src" --lineage land_plant \
  --pip-index-url https://pypi.tuna.tsinghua.edu.cn/simple \
  --pip-trusted-host pypi.tuna.tsinghua.edu.cn

conda activate nlr_capture
python set.py --helixer-mode direct \
  --helixer-conda-env "$HELIXER_ENV" \
  --annotator-dir "$(pwd)/external/NLR-Annotator" \
  --full-check \
  --helixer-gpu 0  # GPU index; for GPUs 0 and 1, use --helixer-gpu 0,1.
```

`--pip-index-url` sets the pip package index. We recommend the 

[Tsinghua TUNA mirror](https://mirrors.tuna.tsinghua.edu.cn/help/pypi/) shown above.

`--env` is the Helixer environment path; `--workdir` holds the `Helixer/`
and `HelixerPost/` source/build directories. If Helixer is already installed,
skip the installer and pass its environment's absolute path to `set.py`.
Check GPU visibility in that environment on the execution node;
see [component checks](#appendix-b-installer-and-configuration-reference).

**Configuration:** run `set.py` from `nlr_capture` in either mode. It checks
installed components and writes `pipe.config`; it does not install them.
If configuration already exists, append `--force` to intentionally replace
it. For GPUs 0 and 1, use `--helixer-gpu 0,1` in either command.

`--full-check` checks Helixer startup, HelixerPost availability, a readable
model and TensorFlow GPU visibility before writing configuration. A successful
chromosome 5 run then checks the analysis workflow.

### 3. Run the bundled example

```bash
bash test/run_test.sh
```

The example uses the bundled `test/TAIR12_ColCC_chr5.fa` and `test/TAIR12_chr5.cleaned.gff`.
Results go to `test/output/`; check `test/output/logs/pipeline.log` and
`test/output/final/`. Input validation should report **49818 CDS** and
`GFF validation passed`. These are input checks, not expected NLR counts.
To change the output directory, use `OUT_DIR=/path/to/test_output bash test/run_test.sh`.

### 4. Analyze your data

After completing configuration in step 2, run the package entry point. You can
run this command from any working directory; replace `/path/to/NLR-Capture`
with the package location and use absolute paths for the input and output files:

```bash
bash /path/to/NLR-Capture/nlr_capture.sh \
  --genome /data/species/genome.fa \
  --gff /data/species/annotation.gff3 \
  --out /data/results/species
```

The entry point automatically loads `/path/to/NLR-Capture/pipe.config`.
`--gff` is for an annotated run; provide an uncompressed GFF3 containing CDS
features and valid `ID`/`Parent` relationships, with sequence IDs matching the
genome FASTA. For genome-only prediction, omit `--gff`. Use a new output
directory when inputs or parameters change. `nlr_capture.sh` runs sequentially
on the current machine. On a Slurm cluster, use the submission entry point below.

For annotated runs, key outputs are `final/combined_nlr.gff`,
`final/combined_nlr.pep` and `final/results.tsv`. Check
`logs/pipeline.log` and per-tool logs for run details. See
[output interpretation](#appendix-d-inputs-outputs-and-logs) for other files
and the genome-only outputs.

### Run on a Slurm cluster

Use the same dependencies, `set.py`, `pipe.config` and analysis parameters as
above. Keep the package, environments, model and data on storage accessible
from the compute nodes. Slurm assigns GPUs; leave `--helixer-gpu` unset during
configuration. Run GPU checks inside an allocated GPU job, not on a login node.

Copy the resource template and edit the partition names, memory and time limits
to match your cluster (`64G` and `24:00:00` are examples, not measured requirements):

```bash
cp /path/to/NLR-Capture/config/slurm.json.example /path/to/NLR-Capture/slurm.json
vi /path/to/NLR-Capture/slurm.json
```

Preview the jobs from any directory; this does not submit jobs or create files:

```bash
bash /path/to/NLR-Capture/nlr_capture_slurm.sh \
  --genome /data/species/genome.fa \
  --gff /data/species/annotation.gff3 \
  --out /data/results/species \
  --dry-run
```

Remove `--dry-run` to submit. The launcher creates this dependency chain:

```mermaid
flowchart LR
    A["CPU job<br/>Steps 1–6: translate, search, merge, extract"]
    B["GPU job<br/>Step 7: Helixer"]
    C["CPU job<br/>Steps 8–10: Liftoff, filter, Resistify, QC"]
    A -->|afterok| B -->|afterok| C
```

The jobs execute the same stage functions as a local run. Existing protein
filtering, overlap handling, final QC, resource monitoring and stage timing
remain available. Pipeline results stay under `--out`; job scripts, configuration
snapshots, job IDs and scheduler stdout/stderr go under `<out>.slurm/<submission>/`.
Append `--resume` to resubmit an interrupted chain; `--rerun-from step7` forces
Helixer and the later stages. See the [Slurm guide](docs/slurm.md) for resource
settings, monitoring, cancellation and cluster testing.

### Resume and rerun

| Option | Behavior |
| --- | --- |
| `--resume` | Reuse verified completed stages |
| `--resume --dry-run` | Preview reuse without creating output files |
| `--rerun-from step4` | Force nhmmer and subsequent stages |
| `--rerun-from step7` | Force Helixer and subsequent stages |
| `--rerun-from step9` | Force Resistify, merging and QC |
| `--rerun-from step10` | Force final QC |

An invalid upstream marker moves the restart point back. Preserve results
you need before forcing a rerun. Use a new output directory for different
inputs, releases or external environments. See [operations](docs/operations.md).

## Appendix A. Optional domestic mirrors

Run before installation. Conda uses a project-specific configuration file;
the Cargo section below edits the user configuration in `~/.cargo/`.

### Conda

```bash
mkdir -p "$HOME/.config/nlr_capture"
export CONDARC="$HOME/.config/nlr_capture/condarc.yml"
[ ! -f "$CONDARC" ] || cp -p --backup=numbered "$CONDARC" "$CONDARC.bak"
cat > "$CONDARC" <<'EOF'
channels:
  - conda-forge
  - bioconda
  - defaults

default_channels:
  - https://mirrors.sustech.edu.cn/anaconda/pkgs/main
  - https://mirrors.sustech.edu.cn/anaconda/pkgs/r
  - https://mirrors.sustech.edu.cn/anaconda/pkgs/msys2

custom_channels:
  bioconda:        https://mirrors.sustech.edu.cn/anaconda/cloud
  conda-forge:     https://mirrors.sustech.edu.cn/anaconda/cloud
  menpo:           https://mirrors.sustech.edu.cn/anaconda/cloud
  msys2:           https://mirrors.sustech.edu.cn/anaconda/cloud
  pytorch:         https://mirrors.sustech.edu.cn/anaconda/cloud
  pytorch-lts:     https://mirrors.sustech.edu.cn/anaconda/cloud
  simpleitk:       https://mirrors.sustech.edu.cn/anaconda/cloud
show_channel_urls: true
EOF
conda clean --index-cache --yes
```

### pip

```bash
export PIP_INDEX_URL="https://pypi.tuna.tsinghua.edu.cn/simple"
```

### Cargo / HelixerPost

Run before the Helixer installer `bash scripts/install_helixer.sh` or `cargo build --release`:

```bash
unset CARGO_HOME  # Use the default ~/.cargo directory.
mkdir -p ~/.cargo
vim ~/.cargo/config.toml
```

Add or update these sections; keep unrelated settings:

```toml
[source.crates-io]
replace-with = "tuna"

[source.tuna]
registry = "https://mirrors.tuna.tsinghua.edu.cn/git/crates.io-index.git"

[registries.tuna]
index = "https://mirrors.tuna.tsinghua.edu.cn/git/crates.io-index.git"
```

`tuna` is the mirror alias. If `~/.cargo/config` also exists, check it first;
Cargo gives that legacy file priority. 

Help: [Conda](https://mirrors.tuna.tsinghua.edu.cn/help/anaconda/), [pip](https://mirrors.tuna.tsinghua.edu.cn/help/pypi/), [Cargo](https://mirrors.tuna.tsinghua.edu.cn/help/crates.io-index.git/).

## Appendix B. Installer and configuration reference

### Installer parameters

`scripts/install_helixer.sh`

| Parameter | Value | Default | Description |
| --- | --- | --- | --- |
| `--env`, `-e` | Name or path | `helixer` | Target environment; the current installer checks for Python 3.10. |
| `--workdir`, `-w` | Directory | `$HOME` | Parent of Helixer/HelixerPost source and build directories. |
| `--lineage`, `-l` | Lineage | `land_plant` | Model lineage. |
| `--model-dir`, `-m` | Directory | `~/.local/share/Helixer/models/` | Model download root. |
| `--conda-root`, `-c` | Directory | Auto-detected | Conda installation root containing `conda.sh`. |
| `--pip-index-url` | URL | Inherited pip settings | pip package index. |
| `--pip-trusted-host` | Host name | Unset | Usually unnecessary with HTTPS. |
| `--tf-version` | Version | `2.15.1` | TensorFlow CUDA-extra installation version. |
| `--rust-version` | Version | `1.100.0` | Conda Rust version. |
| `--cpu`              | None         | Disabled                         | Skip CUDA-extra installation; does not force CPU execution.  |
| `--skip-models`      | None         | Disabled                         | Skip model downloads when a model is already prepared.       |
| `--help`, `-h`       | None         | Disabled                         | Print installer help.                                        |

### Configuration parameters

`set.py`

| Parameter | Value | Description |
| --- | --- | --- |
| `--helixer-mode` | `direct`, `sif` or `auto` | Helixer execution mode. |
| `--sif` | File path | Existing SIF image path. |
| `--helixer-conda-env` | Environment prefix | Full path to the Helixer environment. |
| `--annotator-dir` | Directory | Contains the NLR-Annotator JAR, `mot.txt` and `store.txt`. |
| `--conda-root` | Installation root | Contains `etc/profile.d/conda.sh`. |
| `--helixer-gpu` | GPU indices | `0` for one GPU; `0,1` makes both GPUs visible. |
| `--threads` | Integer | Tool worker threads. |
| `--slop-bp` | Integer | Candidate-region flanking length in bp. |
| `--helixer-extra-args` | Quoted argument string | Additional Helixer arguments in direct and SIF modes. |
| `--check-only` | None | Check dependencies without writing configuration. |
| `--force` | None | Replace the existing `pipe.config`. |
| `--runtime` | Executable path | Singularity or Apptainer runtime. |
| `--helixer-exec` | Executable path | Direct Helixer executable. |
| `--helixer-conda-root` | Installation root | Conda installation used for Helixer. |
| `--full-check` | None | Also check Helixer, model and GPU. |
| `--config-out` | File path | Write a separate configuration. |
| `--monitor-resources` | None | Enable process-tree and system resource monitoring. |
| `--monitor-interval` | Seconds, default `30` | Resource sampling interval. |
| `--gpu-min-free-mb` | MiB, default `0` | Free memory required per GPU, zero disables waiting. |
| `--gpu-wait-timeout` | Seconds, default `3600` | Maximum pre-Helixer GPU wait. |

```bash
# Edit these paths, then update direct-mode configuration.
conda activate nlr_capture
HELIXER_ENV="$HOME/.conda/envs/helixer"
ANNOTATOR_DIR="$(pwd)/external/NLR-Annotator"
python set.py --helixer-mode direct \
  --helixer-conda-env "$HELIXER_ENV" \
  --annotator-dir "$ANNOTATOR_DIR" \
  --threads 20 \
  --slop-bp 50000 \
  --helixer-gpu 0 \
  --force
```

```bash
# Check the installed Helixer environment; edit its path if needed.
conda activate "$HOME/.conda/envs/helixer"
Helixer.py --help
helixer_post_bin --version
python -m pip check
python -c 'import tensorflow as tf; print(tf.config.list_physical_devices("GPU"))'
```

Use a new `--workdir` for a different source ref or modified checkout.
Manual alternative: [upstream installation](https://github.com/usadellab/Helixer/blob/v0.3.7/docs/manual_install.md).

### NLGenomeSweeper consensus sequences

NLR-Capture uses consensus FASTA files from
[NLGenomeSweeper](https://github.com/ntoda03/NLGenomeSweeper).
The files are included under `data/`: `combined_consensus.fa` contains the
reference NB-ARC and Vitis class-specific consensus proteins used by NLGS3;
`Vitis_vinifera_NB-ARC_consensus.NLG_based.fa` is its Vitis NB-ARC profile
reference. The pipeline reads these bundled files by default, so downloading
them separately is only needed if the bundled files are missing. The upstream
project's current `master` branch provides these same files.

To download the files again from the upstream `master` branch, run this from
the package directory:

```bash
mkdir -p data
curl -fL "https://raw.githubusercontent.com/ntoda03/NLGenomeSweeper/master/data/combined_consensus.fa" \
  -o data/combined_consensus.fa
curl -fL "https://raw.githubusercontent.com/ntoda03/NLGenomeSweeper/master/data/Vitis_vinifera_NB-ARC_consensus.NLG_based.fa" \
  -o data/Vitis_vinifera_NB-ARC_consensus.NLG_based.fa
```

NLGS3 automatically builds a temporary protein BLAST database from
`combined_consensus.fa` during a normal run. To create a persistent index
manually, run this from the package directory (BLAST+ must be available):

```bash
makeblastdb -in data/combined_consensus.fa -dbtype prot \
  -out data/combined_consensus_db
```

BLAST+ writes the index files alongside the chosen output prefix. Rebuild the
index after replacing the FASTA. The pipeline's temporary index is recreated
from the configured consensus FASTA when needed.

### Manual Helixer installation

<details>
<summary>Manual alternative to the direct installer</summary>

Run these steps **instead of** the installer in 2B, with a fresh environment
and source directory. The version choices mirror the installer defaults.

```bash
ROOT="$(pwd -P)"
HELIXER_ENV="$HOME/.conda/envs/helixer"
SRC="$ROOT/external/helixer-src"
mkdir -p "$SRC"
conda create -y -p "$HELIXER_ENV" python=3.10 pip
conda activate "$HELIXER_ENV"
python -m pip install --upgrade pip wheel
source "$ROOT/config/versions.env"
git clone https://github.com/usadellab/Helixer.git "$SRC/Helixer"
git -C "$SRC/Helixer" checkout --detach "$HELIXER_REV"
(
  cd "$SRC/Helixer" &&
  python -m pip install -r requirements.3.10.txt &&
  python -m pip install .
)
python -m pip install 'tensorflow[and-cuda]==2.15.1'
```

Build HelixerPost in that same environment. `$CONDA_PREFIX` is the directory
of the currently active environment. Check it before installing the binary.

```bash
echo "$CONDA_PREFIX"
conda install -y --override-channels -c conda-forge 'hdf5=1.14.*' rust=1.100.0 pkg-config
git clone https://github.com/usadellab/HelixerPost.git "$SRC/HelixerPost"
git -C "$SRC/HelixerPost" checkout --detach "$HELIXERPOST_REV"
(
  set -e
  cd "$SRC/HelixerPost"
  export HDF5_DIR="$CONDA_PREFIX"
  export PKG_CONFIG_PATH="$CONDA_PREFIX/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
  export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:${LD_LIBRARY_PATH:-}"
  export RUSTFLAGS="-C link-args=-Wl,-rpath,$CONDA_PREFIX/lib"
  cargo build --release
  install -m 755 target/release/helixer_post_bin "$CONDA_PREFIX/bin/helixer_post_bin"
)
fetch_helixer_models.py -l land_plant
```

Return to the environment checks in step 2B, then configure from `nlr_capture`.

</details>

## Appendix C. Models and SIF version

### Model download

For the official downloader, activate the Helixer environment and run
`fetch_helixer_models.py -l land_plant`. In SIF mode, run the downloader with
`singularity exec` or `apptainer exec`. The manual download below also supports
resuming an interrupted model download.


```bash
mkdir -p "$HOME/.local/share/Helixer/models/land_plant"
curl -fL --retry 3 \
  https://raw.githubusercontent.com/usadellab/Helixer/main/resources/model_list.csv \
  -o "$HOME/.local/share/Helixer/models/model_list.csv"
curl -fL --retry 5 -C - \
  'https://zenodo.org/records/10836346/files/land_plant_v0.3_a_0080.h5?download=1' \
  -o "$HOME/.local/share/Helixer/models/land_plant/land_plant_v0.3_a_0080.h5"
```

Use installer `--skip-models` after preparing the cache. For direct-mode
inference with the local model:

```bash
conda activate nlr_capture
HELIXER_ENV="$HOME/.conda/envs/helixer"  # Edit the environment path.
MODEL_FILE="$HOME/.local/share/Helixer/models/land_plant/land_plant_v0.3_a_0080.h5"
python set.py --helixer-mode direct \
  --helixer-conda-env "$HELIXER_ENV" \
  --annotator-dir "$(pwd)/external/NLR-Annotator" \
  --helixer-extra-args "--model-filepath $MODEL_FILE --subsequence-length 64152" \
  --helixer-gpu 0 \
  --force
```

Both modes accept explicit model paths in extra arguments. SIF binds those paths read-only. Model paths in extra arguments must not contain spaces.

### SIF image tag

The following SIF image tag is provided as an example. This release candidate
has not completed a real SIF run.

**`docker://gglyptodon/helixer-docker:helixer_v0.3.8_cuda_12.2.2-cudnn8`**.

```bash
mkdir -p external
singularity pull "$(pwd)/external/helixer.sif" \
  docker://gglyptodon/helixer-docker:helixer_v0.3.8_cuda_12.2.2-cudnn8
```

## Appendix D. Inputs, outputs and logs

### Inputs

Genome FASTA IDs must be unique and nonempty, with IUPAC DNA characters.
Blank GFF3 lines are ignored. An embedded `##FASTA` section is excluded from
`qc/annotation.gff`. Initial proteins can be supplied with `--pep`, using
matching transcript IDs. CDS records are still required for final translation.

```bash
# Regenerate the cleaned GFF only if needed.
python scripts/clean_genes_without_mrna.py \
  -i test/TAIR12_chr5.gff \
  -o test/TAIR12_chr5.cleaned.gff \
  --remove-orphan-parents

# Inspect a completed run; edit the output path.
OUT_DIR="$(pwd)/test/output"
tail -n 50 "$OUT_DIR/logs/pipeline.log"
ls "$OUT_DIR/final"

# Helper tests and cleanup preview; no GPU analysis is started.
python -B -m unittest discover -s test -p 'test_*.py'
bash scripts/clean_nlgs3_intermediates.sh "$OUT_DIR"
```

Use uncompressed GFF3 with CDS for complete final outputs. Annotation runs
write merged GFF/proteins/tables to `final/`; genome-only runs use
`helixer/helixer_resistify/`. Protein filtering excludes non-M starts and
non-standard amino acids; additions are selected against the filtered original
NLR annotation. Intermediate gene lists are in `resistify_work/`

Use a new output directory after input changes.
`--resume` verifies stage signatures and output checksums. Runs from previous
pipeline releases without an NLR-Capture v1.1 run record are not adopted.

### Protein filtering and NLR selection

Proteins are converted to uppercase and must start with `M` and contain only
`ACDEFGHIKLMNPQRSTVWY`. Empty sequences, `X`, `*` and `.` are excluded.

Filtering is applied per transcript. A gene enters `origin_nlr.gff` when at
least one passing transcript is identified as an NLR. Rejected isoforms do
not disqualify other isoforms. Mapped Helixer genes are compared with this
filtered original NLR annotation. An overlap on either strand excludes a
prediction. The remaining predictions undergo the same protein filter and
Resistify classification. Overlaps among additions are reported by QC.

A gene may have multiple transcripts, so gene and protein counts can differ.

### Outputs & Logs

Final results are under:

```text
final/origin_nlr.gff
final/helixer_add_nlr.gff
final/combined_nlr.gff
final/combined_nlr.pep
final/results.tsv
final/motifs.tsv
final/nbarc.fasta
```

Helixer-add NLRs are renamed to `<chromosome>add<number>NLR` before merging.
The map is stored in `resistify_work/helixer_add_nlr_rename.tsv`.

Liftoff `.mmi` indexes and `liftoff_intermediate/` are removed automatically.
The normalized `tmp.fa` and `tmp.fa.fai` are removed after the final merge.
Completion is reported in `logs/`; stage signatures are written to `logs/resume/*.done`.

Additional NLR-Capture v1.1 reports are saved alongside the final results.

| File | Contents |
| --- | --- |
| `summary.tsv` | Genome, protein filtering and NLR counts |
| `qc/input_summary.tsv` | Input sequence, gene, transcript and CDS counts |
| `qc/protein_filter_summary.tsv` | Passing and rejected proteins by source |
| `qc/excluded_genes.tsv` | Genes whose annotated isoforms are all in a rejection list |
| `qc/overlaps.tsv` | Gene interval overlaps, regardless of strand |
| `qc/final_validation.tsv` | Applicable QC checks with PASS/FAIL status |
| `resistify_work/*excluded_proteins.tsv` | Protein ID, reason, first residue and invalid characters |
| `logs/stage_times.tsv` | Status and seconds for each stage attempt |
| `logs/cumulative_times.tsv` | Cumulative stage seconds and failure counts |
| `logs/resources-*.tsv` | Resource samples when monitoring is enabled |
| `logs/resource_summary-*.tsv` | Sampled process CPU and RSS peaks |
| `logs/config-*.txt` | Configuration copy for each attempt |
| `logs/version-*.txt` | Pipeline version for each attempt |
| `logs/packages-*.json` | Main Conda package list |

Annotated-run QC checks classification/protein IDs, gene/transcript links,
allowed amino acids, retranslation by gffread and origin/add overlaps.
Genome-only QC reports classification hits and filter accounting.

Enable monitoring with `--monitor-resources --monitor-interval 30` during
configuration. GPU measurements are device-wide. Cumulative time sums stage
attempts and excludes launcher preparation. Optional GPU waiting requires
explicit indices, for example `--helixer-gpu 0 --gpu-min-free-mb 12000
--gpu-wait-timeout 3600`. Choose the threshold for your workload.

### Intermediate file cleanup

NLGS3 temporary directories are removed automatically.  After nhmmer, the
pipeline also removes NLGS3/nhmmer intermediates unless `KEEP_NLGS3_INTERMEDIATES=true`.

Manual cleanup:

~~~shell
bash scripts/clean_nlgs3_intermediates.sh <output_dir>
bash scripts/clean_nlgs3_intermediates.sh <output_dir> \
  --apply --after-nhmmer --include-nhmmer
~~~


By default, NLR-Capture v1.1 retains the profile consensus sequences needed to rerun nhmmer.
Manual `--after-nhmmer` cleanup removes those sequences and can require an
upstream rerun on the next resume.

