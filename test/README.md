# Test data and end-to-end test

A small run of the whole workflow on real reads, to check an installation or a change.

**The test data are not part of the repository.** Put them in `test/data/` (git-ignored) or give their
folder with `--data`. The layout the test expects is below; `make_test_data.py` cuts such a data set out
of your own run.

## Test data layout and files

| Path | What it is |
| --- | --- |
| `data/pod5/test_ivt.pod5` (not distributed) | 500 direct-RNA reads (SQK-RNA004, 4.5 MB): 250 of WarpDemuX barcode `WDX_bc04` (`ivt_mut`) and 250 of `WDX_bc03` (`ivt_wt`), both in one file |
| `data/pod5/test_ivt.pod5.reads.tsv` (not distributed) | the read ids of each sample in the pod5 file |
| `data/reference/200nt_V617F_polya.fa`, `.gtf` (not distributed) | the 158 nt in-vitro transcribed construct and its annotation |
| `config/experiments.yaml` | the test experiment `ivt_test` (`@DATA@` is replaced by `run_test.sh`) |
| `run_test.sh` | makes `test/run/`, runs the workflow and waits for it |
| `check_outputs.sh` | checks the outputs of `test/run/` |
| `make_test_data.py` | how `test_ivt.pod5` was made (maintainers only) |

The test follows the barcoded path: WarpDemuX splits the pod5 file by barcode, Dorado basecalls it
(round 1), the reads are aligned and counted, the reads on the construct are basecalled again at
threshold 0 (round 2), and the two RNAs are compared at position 46.

## Run it

You need the conda environments and Dorado (see [docs/installation.md](../docs/installation.md)).
Run from the `isomod_gwf` environment, in the pipeline folder.
Add `--data /path/to/test_data` if the data are not in `test/data/`.

On a Slurm cluster (the default):

```bash
bash test/run_test.sh --account my_slurm_account --gpu-queue gpu \
    --dorado /path/to/dorado/bin/dorado --model /path/to/models/rna004_sup@v6.0.0
```

On one machine with an NVIDIA GPU (gwf's local backend, four workers):

```bash
bash test/run_test.sh --local \
    --dorado /path/to/dorado/bin/dorado --model /path/to/models/rna004_sup@v6.0.0
```

Without `--dorado` and `--model` the values in `config/pipeline.yaml` are used. The run folder
`test/run/` is made again on every call; every job gets one hour. The compute itself is small (500 short
reads); on a cluster most of the time is spent waiting in the queues. `--timeout <minutes>` (default 240) sets
how long the script waits.

When all jobs are done the script runs `check_outputs.sh`, which checks:

* every file in `results/ivt_test/figures/` and `results/ivt_test/quantity/` is there and not empty,
* `pipeline_info/` has the version, software versions and configuration files,
* NanoCount counted at least 20 reads of the construct in each sample (so both barcodes came through
  WarpDemuX),
* every read in the round-2 BAMs carries modification calls (`ML` tags).

It ends with `All checks passed.` To check an existing run again: `bash test/check_outputs.sh test/run`.
If a job fails, `cd test/run && gwf logs -e <target>` shows its error.

## Unit tests

```bash
python -m pytest -q tests
```

These only build the workflow on fake configurations (no data, no GPU) and test the sample-sheet
converter. They also run on every push (GitHub Actions, `.github/workflows/ci.yml`).

## How the test data were made

The reads come from an in-house run of two in-vitro transcribed RNAs of the same construct, one with
and one without a modification. Reads were chosen at random (seed 1) among the reads that the
round-1 alignment of that run had placed on `200nt_V617F_polya` covering positions 40 to 52 (so every
read spans position 46), from two pod5 files of the run:

```bash
conda activate isomod_pod5
python test/make_test_data.py --pod5 /path/to/run_0.pod5 /path/to/run_1.pod5 \
    --ids ivt_mut=ivt_mut_read_ids.txt --ids ivt_wt=ivt_wt_read_ids.txt \
    --n 250 --out test/data/pod5/test_ivt.pod5
```

Read ids and raw signal are kept. The run information is anonymised: flow cell, sample, experiment,
protocol run and acquisition ids, host name and all start times are replaced by fixed values, and
only the context and tracking tags that describe the chemistry and the device type are kept
(kit, sample rate, flow cell product code, software versions). The script reads the written file back
and stops if any original identifier is still in it.

Write the output to a local disk: the pod5 writer can fail on cloud-synced folders (OneDrive and
similar), leaving `.tmp-reads` files and an unreadable pod5.
