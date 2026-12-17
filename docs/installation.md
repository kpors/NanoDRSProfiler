# Installation

## Conda environments

Every step activates a conda env, named under `conda_envs` in `config/pipeline.yaml`. The folder `envs/` has one file per env, made for the linux-64 cluster:

| `conda_envs` key | env | file | used by |
|---|---|---|---|
| (none: run `gwf` here) | `isomod_gwf` | `envs/isomod_gwf.yml` | `gwf status` / `gwf run`, the Excel scripts (`make_experiments_yaml.py`, `make_samplesheet_template.py`) |
| `dorado` | `isomod_dorado` | `envs/isomod_dorado.yml` | Basecall, MergeBasecalls, TransgeneAlign, Align, Filter, R2ReadIds, R2Basecall, R2Align, R2Filter, PipelineInfo (samtools; Dorado runs from `dorado.bin`) |
| `pod5` | `isomod_pod5` | `envs/isomod_pod5.yml` | SplitPod5 (pod5 files larger than `dorado.max_pod5_bytes`), R2Pod5 (round-2 reads) |
| `warpdemux` | `isomod_warpdemux` | WarpDemuX's own `environment.yml`, see below | Demux, PlanSplit (only for samples with barcodes) |
| `modkit` | `isomod_modkit` | `envs/isomod_modkit.yml` | PileupM6A, Pileup2O |
| `uncalled4` | `isomod_uncalled4` | `envs/isomod_uncalled4.yml` | U4Align, Convert, PlotSignature, SignaturesPDF, PerReadCurrentPDF |
| `nanocount` | `isomod_nanocount` | `envs/isomod_nanocount.yml` | NanoCount |
| `isoquant` | `isomod_isoquant` | `envs/isomod_isoquant.yml` | TransgeneIsoQuant, IsoformGroup, IsoformRef, IsoExtract, IsoRealign, IsoQuant, IsoTables, IsoPlots |
| `plot` | `isomod_isoquant` | `envs/isomod_isoquant.yml` | CleanInput, BuildTranscriptome, TransgeneRef, TransgeneAlignRef, SplitBam, QuantTable, ZoomPlot |
| `gffread` | `isomod_isoquant` | `envs/isomod_isoquant.yml` | TransgeneIsoforms |
| `sqanti3` | `isomod_sqanti3` | `envs/isomod_sqanti3.yml` | Sqanti3QC, Sqanti3Filter |

Create them once on the cluster, from the NanoDRSProfiler folder:

```bash
bash envs/create_all.sh                         # every env; existing ones are skipped
mamba env create -f envs/isomod_isoquant.yml    # or one at a time (conda env create -f ... works too)
```

You only need the envs of the steps you use. For example, `isomod_sqanti3` is only needed with `discover_isoforms: yes` and `transgene_discovery.run_sqanti3: true`, .

**You can use existing envs instead.** Put their names under `conda_envs` in `pipeline.yaml`. Each one must provide what the table and the comment block at the top of its yml list.

* **Dorado** is not a conda package; install it and its models as in the next section, "Dorado and models". The `isomod_dorado` env only provides samtools.
* **pod5** is installed by pip from PyPI (`pod5==0.3.49`, which brings its own pyarrow 22) in `isomod_pod5` and `isomod_uncalled4`, not from bioconda. The bioconda pod5 build cannot read VBZ-compressed signal: SplitPod5 and `uncalled4 align` would fail with `'pyarrow.lib.ExtensionScalar' object has no attribute 'as_buffer'`. Do not add `pod5` or `pyarrow` as conda packages to those envs. The PyPI wheels need glibc 2.28 or newer (RHEL/Rocky 8 or later) on the compute nodes.
* **Uncalled4** is installed by pip from PyPI (`uncalled4==4.1.0`) and builds a C++ extension with the conda compilers in the yml. If that step fails, the rest of the env is still created. Finish it with `conda activate isomod_uncalled4 && pip install --no-build-isolation uncalled4==4.1.0`.
* **SQANTI3** comes from bioconda (`sqanti3` 6.1), which puts `sqanti3_qc.py` and `sqanti3_filter.py` on PATH. These are the defaults of `transgene_discovery.sqanti3_qc / sqanti3_filter`. The env is large (R and many tools). Fallback: create SQANTI3's own environment from its GitHub release (`SQANTI3.conda_env.yml`), set `conda_envs.sqanti3` to its name, and set the two commands to `python /path/to/SQANTI3/sqanti3_qc.py` and `python /path/to/SQANTI3/sqanti3_filter.py`.
* **WarpDemuX** (only for runs with barcoded samples) is on neither conda nor PyPI. Install it from its GitHub repository (https://github.com/KleistLab/WarpDemuX) into the env `isomod_warpdemux` (the name under `conda_envs.warpdemux`):

  ```bash
  # Clone this repository with the adapt submodule
  git clone --recursive https://github.com/KleistLab/WarpDemuX.git [path/to/store/WarpDemuX]

  # Create a new conda environment using the environment.yml file
  # We advise to use mamba instead of conda for speed
  mamba env create -n isomod_warpdemux -f [path/to/store/WarpDemuX]/environment.yml
  conda activate isomod_warpdemux

  # install in editable mode
  pip install -e [path/to/store/WarpDemuX]
  ```

  No extra pod5 step is needed: WarpDemuX's `environment.yml` installs pod5 with pip from PyPI (`pod5==0.3.23`, in its `pip:` block), not from bioconda, so it reads VBZ-compressed pod5 files (the bioconda build cannot, see pod5 above). If you use an older WarpDemuX env, check with `conda list pod5`: the channel column must say `pypi`. If it names a conda channel, run `pip install --force-reinstall "pod5==0.3.23"` in that env. The demux steps run `scripts/pod5_split_tools.py collect/plan` in it (standard library only).

## Dorado and models

Dorado (basecalling and alignment) is ONT's program, not a conda package. You install it once in a folder of your own, download the models next to it, and tell `config/pipeline.yaml` where both are. On the cluster:

1. **Download Dorado.** The versions are listed on the Dorado GitHub releases page (https://github.com/nanoporetech/dorado/releases). Download the linux-x64 build of a version from ONT's CDN, unpack it, and check that it runs:

   ```bash
   mkdir -p /path/to/programs && cd /path/to/programs
   VERSION=2.1.2                      # the version you chose
   wget https://cdn.oxfordnanoportal.com/software/analysis/dorado-${VERSION}-linux-x64.tar.gz
   tar -xzf dorado-${VERSION}-linux-x64.tar.gz
   ./dorado-${VERSION}-linux-x64/bin/dorado --version
   ```

2. **Download the models into one folder.** List the models this Dorado version knows, and pick the exact names from that list:

   ```bash
   DORADO=/path/to/programs/dorado-2.1.2-linux-x64/bin/dorado
   MODELS=/path/to/models/dorado
   mkdir -p $MODELS
   $DORADO download --list
   ```

   You need:
   * the RNA004 basecall model. The default in `pipeline.yaml` is `rna004_sup@v6.0.0`; check that the list shows this exact name for your Dorado version, or take the RNA004 `sup` model it does show;
   * the modified-base models of that basecall model, one for each `dorado.modified_bases` entry in `pipeline.yaml` (`m5C_2OmeC`, `inosine_m6A_2OmeA`, `pseU_2OmeU`, `2OmeG`). Their names in the list start with the basecall model's name and end with the modification. Take the ones that belong to your basecall model and version. Their exact names are not repeated here because they change between Dorado releases.

   Download all of them into the same folder, because Dorado looks for the modification models next to the basecall model:

   ```bash
   $DORADO download --model rna004_sup@v6.0.0 --models-directory $MODELS
   $DORADO download --model <modification model name from the list> --models-directory $MODELS   # once per modification
   ls $MODELS
   ```

3. **Point `config/pipeline.yaml` at them.** `dorado.bin` is the path to `.../bin/dorado`, and `dorado.model` is the path to the basecall model folder, e.g.:

   ```yaml
   dorado:
     bin: /path/to/programs/dorado-2.1.2-linux-x64/bin/dorado
     model: /path/to/models/dorado/rna004_sup@v6.0.0
     modified_bases: [m5C_2OmeC, inosine_m6A_2OmeA, pseU_2OmeU, 2OmeG]
   ```

4. **Check that it works**, on a GPU node (on a login node Dorado may stop with an `OMP: Error #13` affinity error; `export KMP_AFFINITY=disabled` avoids it) (e.g. `srun --account=<account> --partition=gpu-l40s --gres=gpu:1 --pty bash`), with one small pod5 file:

   ```bash
   $DORADO basecaller $MODELS/rna004_sup@v6.0.0 /path/to/one_file.pod5 \
       --modified-bases m5C_2OmeC inosine_m6A_2OmeA pseU_2OmeU 2OmeG \
       --emit-moves --estimate-poly-a --max-reads 10 > test.bam
   samtools view test.bam | head -2    # reads with MM / ML (modifications), mv (moves) and pt (poly(A)) tags
   $DORADO basecaller --help 2>&1 | grep modified-bases-threshold   # the pipeline needs this option (round 2)
   ```

   An error about a missing modification model means that model is not in the folder, or not the one matching the basecall model.

**Versions must match.** A model only works with Dorado versions that know it, and newer models may need a newer Dorado. If you update one, check the other with `dorado download --list`. WarpDemuX (barcoded samples) also needs a model that matches your data and chemistry; set it as `warpdemux_model` of the run, following WarpDemuX's own instructions (https://github.com/KleistLab/WarpDemuX).
