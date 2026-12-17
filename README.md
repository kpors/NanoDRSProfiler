<p align="center">
  <img src="docs/logo.svg" alt="NanoDRSProfiler" width="640">
</p>

<p align="center">
  <a href="https://github.com/kpors/NanoDRSProfiler/actions/workflows/ci.yml"><img src="https://github.com/kpors/NanoDRSProfiler/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <img src="https://img.shields.io/badge/workflow-gwf-1A9BA6" alt="gwf">
  <img src="https://img.shields.io/badge/license-MIT-F28C28" alt="MIT">
</p>

# NanoDRSProfiler

A [gwf](https://gwf.app) workflow that takes Oxford Nanopore direct RNA sequencing (DRS) reads from raw
pod5 files to per-transcript RNA modification profiles and isoform structures. It is built for
transgene and minigene constructs next to the endogenous transcriptome: it adds the constructs (and
their newly found isoforms) to the reference, measures RNA modifications at chosen positions with two
independent methods (Dorado's modified-base calls and Uncalled4 signal comparison), and shows the
splicing and poly(A) length of each isoform. It runs on a Slurm cluster with GPU nodes.

## Quick start

```bash
git clone https://github.com/kpors/NanoDRSProfiler.git && cd NanoDRSProfiler
bash envs/create_all.sh                      # conda environments (once)
conda activate isomod_gwf
bash test/run_test.sh                        # small test on Slurm (one GPU job), about 30 minutes
```

Dorado is installed separately ([docs/installation.md](docs/installation.md#dorado-and-models)). Then
follow the [step-by-step guide](#step-by-step) for your own data.

## Requirements

* **conda/mamba**. The environments in `envs/` pin the tool versions, including **gwf**.
* **Dorado** (ONT's basecaller) with an RNA004 model and its modified-base models, and a Dorado version
  that has `--modified-bases-threshold`. See [docs/installation.md](docs/installation.md).
* **Linux with a Slurm cluster and GPU nodes** for the Dorado jobs. A workstation with an NVIDIA GPU can
  run the test with gwf's local backend.
* **WarpDemuX** only for barcoded (multiplexed) samples; installed by hand, see
  [docs/installation.md](docs/installation.md).
* **Compute for a full run:** basecalling takes a GPU job per 10 GB of pod5; alignment and Uncalled4 ask
  for 16 cores and 64 GB; transgene isoform discovery builds a minimap2 index of the whole genome (64 GB).
  Every request can be changed in `config/pipeline.yaml` (`resources:`).

## What it does

| Step | Tool |
|---|---|
| Basecalling with modified bases (m5C/2'-O-Me-C, m6A/inosine/2'-O-Me-A, pseU/2'-O-Me-U, 2'-O-Me-G), moves and poly(A) length, once per pod5 folder (round 1, threshold 0.05) | Dorado |
| *Optional:* demultiplexing of barcoded samples | WarpDemuX |
| Clean copies of the reference inputs (safe names, FASTA letters) | `scripts/clean_inputs.py` |
| *Optional:* new isoforms of transgenes with incomplete annotation, added to the reference | minimap2, IsoQuant, SQANTI3 |
| Alignment to the transcriptome + transgenes, primary-read filter | dorado aligner, samtools |
| Transcript counts | NanoCount |
| Round 2: re-basecalling of the reads on the transcripts of interest with every modification call kept (threshold 0) | pod5, Dorado |
| Modification % per position (m6A, 2'-O-methylation) and coverage, per transcript | modkit |
| Per-read signal at each position, test vs. control (KS test), next to Dorado's calls | Uncalled4 |
| Isoform structures, % of reads per isoform, poly(A) length, sashimi plot, splice patterns | minimap2, IsoQuant |
| Record of configs, tool versions and conda environments | `pipeline_info/` |

Modifications are profiled **per reference transcript**: each read counts for the transcript its
primary alignment is on (see [docs/output.md](docs/output.md#modifications-are-per-transcript-not-per-isoform)).

## Step by step

All commands are run in a terminal on the cluster. `/path/to/NanoDRSProfiler` is the folder you cloned,
and `/path/to/20261211_my_analysis` is a new folder for one analysis.

### 1. Install (once)

```bash
git clone https://github.com/kpors/NanoDRSProfiler.git
cd NanoDRSProfiler
conda config --set channel_priority strict
bash envs/create_all.sh                      # all isomod_* environments; existing ones are skipped
```

Install Dorado and download its models, and WarpDemuX if you have barcoded samples:
[docs/installation.md](docs/installation.md).

### 2. Run the test (recommended)

```bash
cd /path/to/NanoDRSProfiler
conda activate isomod_gwf
bash test/run_test.sh --account my_slurm_account --gpu-queue gpu
```

It ends with "All checks passed." See [test/README.md](test/README.md), also for running it on a GPU
workstation instead.

### 3. Make a run folder

```bash
python /path/to/NanoDRSProfiler/new_run.py /path/to/20261211_my_analysis
cd /path/to/20261211_my_analysis
```

This makes `config/` (settings and the sample sheet) and a small `workflow.py` that loads the pipeline.
All results, and gwf's own state and logs, stay in this folder, so analyses never mix. A name starting
with the date keeps your analyses in order.

### 4. Describe your runs, experiments and samples

* A **run** is one sequencing run (one flow cell), with its folder of pod5 files.
* An **experiment** is a set of samples with its own reference, transgenes, positions, comparisons and
  isoform targets. A run can hold several experiments, and an experiment can use several runs.
* A **sample** is a sub-folder of a run's pod5 folder, or one barcode in it.

Fill in `config/experiments_template.xlsx` and convert it:

```bash
python /path/to/NanoDRSProfiler/scripts/make_experiments_yaml.py \
    --xlsx config/experiments_template.xlsx --out config/experiments.yaml --check-paths --force
```

or edit `config/experiments.yaml` directly (a commented example). See [Sample sheet](#sample-sheet).

### 5. Edit the settings

Open `config/pipeline.yaml` and set at least:

```yaml
slurm:
  account: my_slurm_account
  gpu_queue: gpu                     # your GPU partition(s)
dorado:
  bin: /path/to/dorado-2.1.2-linux-x64/bin/dorado
  model: /path/to/models/rna004_sup@v6.0.0
genome_fasta: /path/to/genome.fa.gz  # only for transgene isoform discovery or gene isoform targets
genome_gtf: /path/to/genome.gtf.gz   # only for gene isoform targets
```

See [Configuration](#configuration).

### 6. Run

```bash
cd /path/to/20261211_my_analysis
conda activate isomod_gwf
gwf config set backend slurm                 # once per run folder
gwf status                                   # what will run (also checks the configuration)
gwf run                                      # submit the jobs
```

### 7. Follow the run and fix problems

```bash
gwf status                                   # completed / running / failed for every job
gwf status | grep failed                     # only the failed jobs
gwf logs -e <target>                         # error output of one job, e.g. gwf logs -e exp_1_Align_lipo
gwf info <target>                            # its inputs, outputs and command
gwf cancel                                   # stop all running jobs
gwf clean <target>                           # delete a job's outputs so it runs again
gwf run                                      # resubmit; only what is missing or failed runs
```

If a job was killed for memory or time (`OUT_OF_MEMORY` or `TIMEOUT` in its log), raise that step under
`resources:` in `config/pipeline.yaml`, then `gwf clean <target>` and `gwf run`.

### 8. Look at the results

```
results/<experiment>/
├── figures/
│   ├── <experiment>_<transcript>_transcript_modifications_coverage.pdf   modification % and coverage (modkit)
│   ├── <test>_vs_<control>_modification_signatures.pdf                   Uncalled4 signal + Dorado calls per position
│   ├── <experiment>_per_read_current.pdf                                 per-read current of every sample
│   ├── <target>_isoforms_polya_len.pdf                                   isoforms, % reads, poly(A) length
│   └── <target>_sashimi.pdf                                              coverage and junctions
└── quantity/
    ├── <experiment>_nanocount_est_count.tsv / _tpm.tsv                   transcripts x samples
    ├── <experiment>_<sample>_nanocount.tsv
    └── <target>_splice_patterns.tsv
pipeline_info/                configs, pipeline version, tool versions, conda environments
temp/                         everything else
```

[docs/output.md](docs/output.md) explains every figure and file. When the analysis is finished you can
delete `temp/` (but then gwf wants to rerun everything, so keep it while you might rerun steps).

## Sample sheet

The Excel sheet `config/experiments_template.xlsx` has one table per kind of information. Its
`instructions` sheet and the comment on every column header explain the columns; the rows under the
headers are an example to overwrite.

| Sheet | One row per | Columns |
|---|---|---|
| runs | sequencing run | run, pod5_dir, warpdemux_model (only for barcoded samples) |
| experiments | experiment | experiment, transcriptome_fasta, uncalled4_window (optional) |
| samples | sample | experiment, sample, run, pod5_subdir (blank = whole pod5_dir), barcode (`WDX_bc03`; blank = whole folder), condition |
| transgenes | transgene | experiment, id, fasta, gtf, samples (blank = all), discover_isoforms (yes/no), discovery_samples |
| mod_positions | position of interest | experiment, transcript, position (1-based), name |
| isoform_targets | construct or gene | experiment, id, type (construct/gene) |
| uncalled4_comparisons | control | experiment, control, tests (comma-separated); one side blank = single-sample figures |

The converter checks every rule and reports all problems with sheet and row. The full rules, the YAML
format and the options for several transgenes, transgenes per sample and shared runs are in
[docs/configuration.md](docs/configuration.md).

## Configuration

All shared settings are in `config/pipeline.yaml`, with a comment on every line: the output folder,
your Slurm account and GPU partition, Dorado and its models, the conda environments, the parameters of
each step and the cores, memory and walltime of each step (`resources:`). The most important choices:

* `dorado.modified_bases_threshold: 0.05` (round 1) and `dorado.round2.modified_bases_threshold: 0`
  (round 2). Dorado leaves calls below the threshold out of the BAM; round 2 keeps them all, so every
  read that covers a position has a probability there.
* `modkit.filter_threshold: 0.8`: a read counts as modified when its most likely call has at least this
  probability. Used in both modification figures.
* `align.mm2_opts: "-x map-ont -N 10"`: secondary alignments are kept for NanoCount.

To change a memory or time request, e.g. for the alignment:

```yaml
resources:
  align: {memory: 96g, walltime: "08:00:00"}
```

## How gwf decides what to run

* The workflow is a set of **targets** (jobs) with input and output files. A target runs when an output is
  missing or older than an input. **Adding a sample** therefore only runs the new sample's jobs and the
  figures and tables that include it.
* Each pod5 folder is basecalled (and demultiplexed) **once** per run folder, however many experiments use
  it. Run-level target names start with `Run_<run>_<subdir>_`; all others with the experiment name.
* **Changing a setting** is not always noticed. To redo a step, run `gwf clean <target>`; every step
  after it is then redone too.
* `gwf status` reads each reference FASTA once to clean its names and caches the answer in
  `temp/references/inputs/`, so the first `gwf status` with a new genome takes a little longer.

## Testing

```bash
bash test/run_test.sh --account my_slurm_account --gpu-queue gpu
```

runs the whole workflow on a small data set in `test/data/` (reads of two in-vitro transcribed RNAs, a
modified and an unmodified one, with a tiny reference) on the barcoded (WarpDemuX) path, and then checks
the outputs with `test/check_outputs.sh`. The test data are not distributed with the repository; see
[test/README.md](test/README.md) for what the test expects and how to make such a data set. Unit tests of the configuration checks: `python -m pytest tests`.

## Repository layout

```
workflow.py        gwf workflow: reads the config, defines all targets
new_run.py         sets up a run folder (own config, results and gwf state)
templates/         one module of gwf templates per stage
scripts/           helper scripts called by the templates (each takes --help), and the Excel converter
config/            pipeline.yaml, experiments.yaml (commented examples) and the Excel sample sheet
envs/              conda environments + create_all.sh
test/              test data, test configuration and scripts
tests/             unit tests (pytest)
docs/              installation, configuration, output, logo
```

## Development

Every push and pull request is checked on GitHub ([CI](.github/workflows/ci.yml)): code style (ruff),
unit tests (`python -m pytest tests`) and a check that the workflow builds. See
[CHANGELOG.md](CHANGELOG.md) for the version history.

## Citation

If you use this pipeline, please cite this repository (see `CITATION.cff`) and the tools: Dorado, pod5,
WarpDemuX, minimap2, SAMtools, modkit, Uncalled4, NanoCount, IsoQuant, SQANTI3, gffread and gwf.

## License

MIT. See [LICENSE](LICENSE).
