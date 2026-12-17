# Configuration

You describe your runs, experiments and samples either in an Excel sheet or directly in `config/experiments.yaml`. Settings that every experiment shares (output folder, tools, models, conda envs, SLURM resources) are in `config/pipeline.yaml`. Every line there has a comment. Both files are in the `config/` folder of your run folder (made by `new_run.py`).

## Runs, experiments and samples

* A **run** is one sequencing run on one flow cell. It is listed once under `runs:` with its folder (`pod5_dir`), and with one WarpDemuX model if any of its samples has a barcode.
* A run can hold several **experiments**, each in its own sub-folders and/or with its own barcodes. An experiment has its own reference, transgenes, positions, comparisons and isoform targets.
* A **sample** belongs to one experiment. Its `pod5_subdir` is the sub-folder of the run's `pod5_dir` that holds its pod5 files; it is a relative path and may be nested, and blank means `pod5_dir` itself. A sample is a whole `pod5_subdir`, or one barcode in it. Samples with barcodes in the same `pod5_subdir` share one demultiplexing.
* The same sample name in two experiments means two different samples.

Each `pod5_subdir` is basecalled, and demultiplexed if it has barcodes, **once**, however many experiments use it.

A typical layout of a run's `pod5_dir`, with one folder per experiment and sample:

```
run1/                          <- pod5_dir of run1
  exp_1_folder/
    lipo_pod5_folder/
    stx422_pod5_folder/
  exp_2_folder/
    lipo_pod5_folder/
    stx322_pod5_folder/
```

```yaml
runs:
  run1:
    pod5_dir: /data/run1
  run2:                         # a barcoded run, pod5 files directly in pod5_dir
    pod5_dir: /data/run2
    warpdemux_model: WDX12_rna004_v0_4_4
experiments:
  exp_1:
    transcriptome_fasta: /path/gencode.v46.transcripts.fa
    samples:
      - {sample: lipo, run: run1, pod5_subdir: exp_1_folder/lipo_pod5_folder, condition: control}
      - {sample: stx422, run: run1, pod5_subdir: exp_1_folder/stx422_pod5_folder, condition: treated}
      - {sample: ctrl, run: run2, barcode: WDX_bc03, condition: control}
      - {sample: jak2_v617f, run: run2, barcode: WDX_bc04, condition: treated}
    ...                         # transgenes, mod_transcript_positions, uncalled4, isoform_targets
  exp_2:
    transcriptome_fasta: /path/gencode.v46.transcripts.fa
    samples:
      - {sample: lipo, run: run1, pod5_subdir: exp_2_folder/lipo_pod5_folder}   # another lipo sample
      - {sample: stx322, run: run1, pod5_subdir: exp_2_folder/stx322_pod5_folder}
      - {sample: snord_ctrl, run: run2, barcode: WDX_bc03}   # the control shared with exp_1
      - {sample: snoRD_array_wt, run: run2, barcode: WDX_bc05}
    ...
```

The three usual cases:

1. **One experiment per run, samples by barcode:** leave `pod5_subdir` blank (the pod5 files are directly in `pod5_dir`) and give each sample its barcode.
2. **Several experiments in one run, each in its own folders:** each sample names its own `pod5_subdir` (e.g. `exp_1_folder/lipo_pod5_folder`), with or without barcodes.
3. **Two experiments sharing barcodes of one folder:** each experiment lists its own barcodes of that folder. A barcode used by both (e.g. a common control) is split off once and both experiments align the same reads, each to its own reference. It may have a different sample name in each experiment.

The rules (workflow.py and the converter check them and name the entry or row that breaks one):

* `sample` is required, may only contain letters, digits, `_ - .`, is unique within its experiment (also once `-` and other characters are turned into `_`), and cannot be `unclassified`. Sample names are used exactly as given: output files `<exp>_<sample>_...` and the Uncalled4 comparisons use them;
* `run` is a run under `runs:`. `pod5_subdir` is a sub-folder of that run's `pod5_dir`, given relative to it (no `..`, not an absolute path); blank means `pod5_dir` itself;
* a `pod5_subdir` is either barcoded, or used whole by one sample (per experiment). The same folder cannot be used both ways;
* within an experiment, a `pod5_subdir` + barcode, or a whole `pod5_subdir`, appears only once. Across experiments it may be shared, also under different names;
* the `pod5_subdir`s of one run may not overlap. You cannot use both `pod5_dir` itself and a sub-folder of it, or a folder and a folder inside it, because their pod5 files would be counted twice;
* a run with barcoded samples needs its `warpdemux_model` (one per run). Barcodes are written `WDX_bc<number>`, e.g. `WDX_bc03`;
* runs that no experiment uses are skipped;
* an experiment cannot be called `runs` or `references`, and its name cannot start with `Run_` (that prefix marks the run-level targets).

**Adding a barcode to a folder that is already processed** (e.g. a new experiment uses more barcodes of a shared folder): that folder's PlanSplit has to run again, because its barcode list changed. Read lists whose content did not change are left untouched (same file, same timestamp). But gwf resubmits everything that depends on a target it runs, so in one `gwf run` all of that folder's SplitBam steps, and everything after them, would run again. Run it in two steps:

```bash
gwf run Run_<run>_<subdir>_PlanSplit   # wait until it has finished (<subdir> as in the target names below)
gwf run                                # now only the new barcode's SplitBam and its experiment's steps run
```

## Route 1: Excel sample sheet (recommended)

The sheet works like the samplesheets of nf-core pipelines: one table per kind of information, with one row per run, sample, transgene, position and so on.

1. Copy `config/experiments_template.xlsx` and open it. The `instructions` sheet explains the run / experiment / sample model with three short examples, and every column. Hover over a column header to see its comment.
2. Fill in the sheets. The rows under each header are data. The template comes with the example above: overwrite or delete those rows.
   * `runs`: one row per run (run name, `pod5_dir`, WarpDemuX model if it has barcoded samples).
   * `experiments`: one row per experiment (transcriptome FASTA, Uncalled4 window).
   * `samples`: one row per sample of an experiment: experiment, sample name, run, `pod5_subdir` (blank = the whole `pod5_dir`), barcode (blank = the whole folder), condition.
   * `transgenes`: one row per transgene. `fasta` is the transgene's own FASTA (leave it blank if the sequence is already in the transcriptome). `gtf` is its annotation. `samples` (optional, comma-separated) lists the samples that carry the transgene; blank = all samples (see "Transgenes per sample"). Set `discover_isoforms` to yes if the annotation is incomplete. `discovery_samples` (optional, comma-separated, e.g. `jak2_v617f`) limits the discovery to those samples' reads; blank = the transgene's samples.
   * `mod_positions`: one row per transcript position to plot.
   * `isoform_targets`: one row per construct or gene to make isoform plots for.
   * `uncalled4_comparisons`: one row per control, with the test samples separated by commas.
3. Convert it (on the cluster, from your run folder). `--check-paths` checks that all files and folders exist (`pod5_dir` and `pod5_subdir` folders only for runs that an experiment uses):

```bash
python /path/to/NanoDRSProfiler/scripts/make_experiments_yaml.py --xlsx config/my_samples.xlsx \
    --out config/experiments.yaml --check-paths --force
```

The script applies the same rules as workflow.py and reports every problem it finds, with the sheet and row. It does not overwrite an existing `experiments.yaml` unless you add `--force` (the example copied by `new_run.py` is meant to be overwritten). Keep the filled sheet in `config/`: it is then copied to `pipeline_info/config/` with the results. To recreate the template, run `python scripts/make_samplesheet_template.py` (needs openpyxl).

## Route 2: edit `config/experiments.yaml`

`config/experiments.yaml` holds the fully commented example: two runs and two experiments, with one pod5 sub-folder per sample in run1 and barcodes shared between the experiments in run2. It uses every key. Copy the blocks and change the values. The converter in route 1 writes exactly these keys, so the two routes give the same result.

## Several transgenes

An experiment can list several transgenes. If some of them have `discover_isoforms: yes`, the pipeline:

* aligns every read once against the **genome plus all** transgene sequences of the experiment (the transgenes its sample carries, when `samples` is set), in splice mode (`-x splice -k 14`) with `--secondary=no`. Each read goes to the sequence it matches best. Endogenous reads align spliced to their own genomic locus: mature mRNA, but also pre-mRNA, intron retention, novel isoforms and intronic reads. This matters for minigene constructs that carry endogenous intron sequence. A transgene listed without its own `fasta` is taken from `transcriptome_fasta`. A transgene with the name of a genome sequence is an error. A read that fits parts shared by several transgenes (backbone, fluorescent protein, UTRs, polyA signal) goes to the transgene it matches best, instead of giving spurious partial isoforms on the others. Transgenes without discovery are in this alignment as decoys; their reads are not used for discovery;
* keeps only the reads whose primary alignment is on a transgene with discovery, and runs IsoQuant on them. IsoQuant builds the models of each transgene from the reads aligned to it, so discovery stays independent per transgene. Each transgene then gets its own SQANTI3 filter and `temp/<exp>/transgenes/<id>/<id>_isoforms.{fa,gtf,tsv}`;
* uses, per transgene, the reads of its `discovery_samples` only (blank = the transgene's `samples`, i.e. all samples when that is blank), e.g. only the samples that express it, so control reads cannot add models. `discovery_samples` must be a subset of `samples`. The alignment (`TransgeneAlign_<sample>`) is done once per sample that is a discovery sample of at least one transgene (other samples get none). IsoQuant runs once per distinct sample set: transgenes with the same set share a run. The set of all samples is `TransgeneIsoQuant` (`transgenes/_isoquant/`); any other set is `TransgeneIsoQuant_<key>` (`transgenes/_isoquant_<key>/`, whose `samples.txt` lists its samples and transgenes). A transgene without reads in its samples gets empty outputs (no new isoforms). In YAML:

  ```yaml
  transgenes:
    - id: Flag_V617F_mClover3
      fasta: /path/Flag_V617F_mClover3.fa
      gtf: /path/Flag_V617F_mClover3.gtf
      discover_isoforms: yes
      discovery_samples: [stx422, jak2_v617f]   # or one "- name" per line; omit = all samples
  ```

  A name that is not a sample of the experiment (or not one of the transgene's `samples`), a name listed twice, or names separated by something other than commas is an error, and so is `discovery_samples` without `discover_isoforms: yes`;
* in the experiment reference, keeps every transgene and its new isoforms as separate sequences. NanoCount shares reads that fit several of them between them;
* in the isoform plots of a construct, drops reads that also align to another group, e.g. another transgene sharing its backbone (`isoform.read_selection.drop_multimappers: true`). The construct's `qc.tsv` shows how many; set it to `false` to keep them.

Caveat: a transgene read that is closer to the genome than to the transgene is lost from discovery. This can happen when a transgene is mostly endogenous sequence (cDNA or minigene) and the read covers only that part. Transgene-specific parts (tags, UTRs, fluorescent proteins, backbone) usually prevent it.

Transgene discovery needs `genome_fasta` in `pipeline.yaml` (workflow.py and the converter stop with a message otherwise). Dorado takes one reference file, so the genome and the transgenes are copied once into one FASTA. Experiments with the same genome and the same transgene set share that copy (`temp/references/transgene_align/<key>/`); other sets get their own. Every alignment job builds a minimap2 splice index of the whole genome, so `resources.transgene_align` asks for 64 GB memory.

Each transgene's GTF must be on its own sequence (column 1 = the transgene id), and transcript or gene ids may not repeat between transgene GTFs.

## Transgenes per sample (`samples`)

Often every sample carries a different construct, e.g. one cell line per near-identical construct variant, plus a construct they all carry. If every sample's reference held all the variants, every read would also align (as a secondary alignment) to the sibling variants: the isoform plots drop such reads as multimappers, so almost no reads would be left. List, per transgene, the samples that carry it:

```yaml
transgenes:
  - id: AUG269_pAAVS1_Nst_CAG_GFP_snoRDarray1_6xMS2_LpA     # in every sample: no samples key
    fasta: /path/AUG269.fa
  - id: AUG314_pc5_N56rg_e7_12_R2_usss_6xMS2
    fasta: /path/pc5_constructs.fa          # one FASTA may hold all variants: only this id is used
    gtf: /path/AUG314.gtf
    samples: [snoRD_array_usss_d86, snoRD_array_snoRD3]
    discover_isoforms: yes
  - id: AUGXXX_pc5_N56rg_R2_e7_12_usss_S3_wt
    fasta: /path/pc5_constructs.fa
    samples: [snoRD_array_wt]
```

In the Excel `transgenes` sheet, write the sample names comma-separated in the `samples` column. Blank = all samples. What changes when transgenes differ between samples:

* **Reference.** Samples with the same transgene set share one reference: `reference/<exp>_transcriptome_<key>.fa`, made by `<exp>_BuildTranscriptome_<key>` (`<key>`: a hash of the set's transgene ids). `reference/reference_sets.tsv` lists every reference with its transgenes and samples. Only the set's records of a transgene FASTA are added, so one FASTA can hold all variants. With one set (all `samples` blank) the names stay `<exp>_BuildTranscriptome` and `reference/<exp>_transcriptome.fa`. Each sample's `Align_<sample>`, NanoCount, modkit and Uncalled4 steps use its own reference.
* **Discovery.** `TransgeneAlign_<sample>` aligns against the genome plus the sample's own transgenes (`<exp>_TransgeneAlignRef_<key>`, shared per set as before).
* **Isoform targets of type construct** use only the samples that carry the construct (IsoExtract, IsoRealign, IsoQuant, IsoTables, IsoPlots and their sample lists). A read's secondary alignments can then only be to sequences its own sample carries. Gene targets use all samples.
* **Counts.** NanoCount runs on each sample's own reference. In `results/<exp>/quantity/<exp>_nanocount_*.tsv` a transcript that is not in a sample's reference has 0, like a transcript without reads (the table has no separate "absent" value).
* **modkit** piles up, per sample, only the `mod_transcript_positions` transcripts in its reference (a sample with none of them gets no pileup). The coverage figure of a transcript shows only the samples that carry it, so the `common` site filter compares only those samples.
* **Uncalled4.** A comparison uses only the `mod_transcript_positions` transcripts both samples carry (e.g. the construct all samples share). In the per-read current PDF a sample whose reference lacks the transcript shows "not in reference".
* **Errors at DAG build** (workflow.py, and the converter with sheet + row): an unknown or repeated name in `samples`, `discovery_samples` not a subset of `samples`, `samples` on a transgene without its own `fasta` (it comes from the transcriptome, which is in every reference), a construct target or `mod_transcript_positions` transcript that is in no sample's reference (not a transgene id, not a transcriptome sequence, and, when all `samples` are blank, not another record of a transgene FASTA, since then every record of it is added as before; with transgenes per sample only the transgene ids of a FASTA are added: workflow.py reads the transcriptome headers once and caches the answer in `temp/references/inputs/name_cache.json`; the converter checks this with `--check-paths`), and an Uncalled4 comparison whose two samples carry no common position transcript.

## Isoform targets of type gene

Set `genome_fasta` (plain or .gz; the pipeline uses an indexed, cleaned copy; the same genome is used by transgene discovery) and `genome_gtf` in `pipeline.yaml`. The gene can be given by its `gene_name` (e.g. `JAK2`) or its `gene_id`, with or without the version. Its transcripts are found in the reference by their transcript id (the first `|` field of GENCODE headers) or by the gene name (the 6th `|` field).

## Input clean-up (names and letters)

Characters such as `-`, `(`, `)` or blanks in sequence, transcript or gene names, or in file names, break some tools, and so do letters other than A, C, G, T, U, N in a FASTA. So every reference input is first copied, by a `<exp>_CleanInput_<name>_<key>` target, into `temp/references/inputs/<key>/` (`<key>` = a hash of the file's path, `source.txt` there names the original). This covers `transcriptome_fasta`, the transgene `fasta` and `gtf` files, and `genome_fasta` / `genome_gtf`. Each file is copied once, also when several experiments use it, and all later steps read the copies. Your files are never changed.

In the copies:

* **names:** every character outside `A-Z a-z 0-9 _ . |` becomes `_`: in the FASTA sequence names (the first word of each header; the rest of the header line is kept as it is), and in the GTF in column 1 (sequence name) and the values of `gene_id`, `transcript_id`, `gene_name` and `transcript_name`. FASTA and GTF use the same rule, so they keep matching. `|` (GENCODE header fields, used to find a gene's transcripts) and `.` (version suffixes) are kept. Example: `ENST00000381652.4|...|JAK2-201|JAK2|...` becomes `ENST00000381652.4|...|JAK2_201|JAK2|...`;
* **letters:** in the sequences, every character outside `ACGTUN` (IUPAC codes such as R, Y, K, and also X, `*`, `-`, digits) becomes `N`. A, C, G, T, U, N keep their case (lower-case soft-masking stays), the replacement is always upper-case `N`. Blanks at the start or end of a sequence line are dropped;
* **file name:** the same rule on the file name, with `.gz` dropped (the copies are plain text, and the FASTAs are indexed). When letters were replaced, the name gets `_fixedN` before its extension: `GRCh38 (v115).fa.gz` becomes `GRCh38__v115_.fa`, or `GRCh38__v115__fixedN.fa` when it had letters to replace.

Next to each copy, `<copy>.renamed.tsv` lists every name that changed (original, cleaned; for a GTF also the kind: seqname, gene_id, ...), and for a FASTA `<copy>.fixed.tsv` gives the number of letters replaced per sequence. The job log prints a summary.

**Names in the config are cleaned the same way.** The transgene `id`, the `mod_transcript_positions` transcripts and the `isoform_targets` ids (gene names too) can be written as they are in your files (e.g. `JAK2-201` or `AUG269_pAAVS1-Nst-CAG-GFP...`); workflow.py and the converter replace the same characters. Outputs and figures show the cleaned names. Sample, run and experiment names are not cleaned: they keep their strict check (letters, digits, `_ - .`).

Errors, with both names in the message: two different names that become the same after cleaning, in one file (e.g. `Flag-1` and `Flag_1`), between two transgene FASTAs, between a transgene and a transcriptome or genome sequence, or in the config. A FASTA line that looks like a header that lost its `>` is an error too, and is not turned into N: a sequence line with `_ | = : ; , ( ) [ ] / \ " ' >`, blanks between characters, or a letter that is no nucleotide code at all (E, F, I, J, L, O, P, Q, Z) while the characters that would become N make up at least half of the line, e.g. `JAK2`, `Flag` or `ENST00000381652.4`. Lines of nucleotides with IUPAC codes, X, gaps (`-`, `.`), `*` or digits are sequence, however many of these they have (`XXXX...`, `AC------GT`, `ACGT12345678`): those characters become N. Text before the first header is an error as before.

**Why the scan when gwf starts.** gwf needs every output file name when it builds the DAG, and the `_fixedN` marker depends on the file's content. So workflow.py reads each FASTA once (fast block scan, stops at the first letter to replace) and stores the answer in `temp/references/inputs/scan_cache.json`, keyed by the file's path and checked against its size and modification time. A 3 GB genome is scanned once (on the order of 15 s for a plain file, longer for .gz; later `gwf` commands read the cache in milliseconds). A changed file is scanned again, and its copy is remade. If a file changes between `gwf status` and the job, the job stops and asks you to run gwf again.
