# Output

Everything goes into `output_dir` (`config/pipeline.yaml`; by default the run folder itself):

```
<output_dir>/
├── results/<experiment>/
│   ├── figures/
│   │   ├── <experiment>_<transcript>_transcript_modifications_coverage.pdf
│   │   ├── <test>_vs_<control>_modification_signatures.pdf    (<sample>_modification_signatures.pdf for a single sample)
│   │   ├── <experiment>_per_read_current.pdf
│   │   ├── <target>_isoforms_polya_len.pdf
│   │   └── <target>_sashimi.pdf
│   └── quantity/
│       ├── <experiment>_nanocount_est_count.tsv, <experiment>_nanocount_tpm.tsv
│       ├── <experiment>_<sample>_nanocount.tsv
│       └── <target>_splice_patterns.tsv
├── pipeline_info/
│   ├── VERSION                  pipeline version (+ git commit), date, user, host
│   ├── config/                  pipeline.yaml, experiments.yaml and the Excel sheets of config/
│   ├── software_versions.tsv    Dorado and its models, samtools, pod5, modkit, Uncalled4, NanoCount, IsoQuant, ...
│   └── conda_envs/<env>.yml     `conda env export` of every conda environment used
└── temp/                        everything else (below); keep it while you may rerun steps
```

`<transcript>` and `<target>` are the cleaned names (characters other than letters, digits, `_ . -`
become `_` in file names).

## Figures

### `<experiment>_<transcript>_transcript_modifications_coverage.pdf`

One PDF per `mod_transcript_positions` transcript, with an m6A page and a 2'-O-methylation page.
Each page overlays the samples that carry the transcript: the % modified along the whole transcript,
the coverage, and one zoom panel per position of interest (± `zoom_plot.zoom_window` nt), each
position labelled with its reference base. % = reads called modified / all reads with a base at the
position, where a read is called modified when its most likely call has probability ≥
`modkit.filter_threshold` (0.8). Only round-2 calls are used (every read has a call at every base).

### `<test>_vs_<control>_modification_signatures.pdf`

One page per position of a comparison (`uncalled4.comparisons`):

* **upper panel:** Uncalled4 per-read normalised current at the position and `uncalled4.plot_window`
  positions on each side; dots + box per sample, the median of each box and the KS p-value of each
  test–control pair;
* **middle panel:** Dorado's 2'-O-methyl probability of the reference base (Am, Cm, Gm, Um) at the
  same positions; under each box the number of reads, above it the number and % of reads called
  2'-O-methylated (same rule as the coverage figure);
* **lower panel:** every Dorado modification call at the position.

With round-2 calls (threshold 0) the number of reads under each Dorado box equals the number of reads
covering the position, apart from reads with a deletion or another base there. The test sample is
orange, the control grey.

### `<experiment>_per_read_current.pdf`

The per-read current of every Uncalled4 sample, one page per position, with a KS test of each test
sample against its control.

### `<target>_isoforms_polya_len.pdf` and `<target>_sashimi.pdf`

Per `isoform_targets` entry (construct or gene): the IsoQuant isoform structures, the % of reads per
sample (grouped by condition) and the poly(A) length per isoform and sample; and the coverage and
junction read counts per sample (sashimi) with the isoform structures underneath. All coordinates are
1-based positions on the target sequence; for a gene this is its genomic region on the + strand, so
a minus-strand gene reads left to right in the transcript's direction. With an annotation, known
isoforms keep their ids (e.g. `ENST00000381652.4`); new ones are named like `transcript3.<id>.nnic`.
When IsoQuant built no isoform models, the isoform figure says so.

## Tables (`quantity/`)

* `<experiment>_nanocount_est_count.tsv` / `_tpm.tsv`: transcripts × samples, NanoCount estimated
  counts and TPM (0 = not seen, or not in that sample's reference); `<experiment>_<sample>_nanocount.tsv`
  is NanoCount's own table per sample.
* `<target>_splice_patterns.tsv`: reads per splice pattern (the set of junctions a read uses) and sample.

## Modifications are per transcript, not per isoform

Every read is assigned to the one reference sequence its primary alignment is on: an annotated
transcript (e.g. JAK2-201, itself one isoform of JAK2), a transgene, or a discovered transgene isoform
(`<transgene>__<isoform>`). Only the sequences listed in `mod_transcript_positions` are analysed. The
IsoQuant isoform step is separate and does not feed the modification figures. New transgene isoforms
are separate reference sequences, so reads may split between `<id>` and `<id>__*`.

## `temp/`

| Path | Content |
|---|---|
| `temp/runs/<run>/<subdir>/` | per pod5 folder, made once: `basecall/` (round-1 Dorado basecalls), `pod5_parts/` (parts of pod5 files > 10 GB), `demux/`, `split/plan/` (WarpDemuX read lists per barcode, `read_status_counts.tsv`), `barcodes/` (one unaligned BAM per used barcode) |
| `temp/references/` | `inputs/<key>/` cleaned copies of the reference inputs (`source.txt` names the original; `.renamed.tsv`, `.fixed.tsv` list the changes); `transgene_align/<key>/` genome + transgenes for the transgene discovery |
| `temp/<exp>/reference/` | the experiment reference(s); `reference_sets.tsv` with per-sample transgenes |
| `temp/<exp>/transgenes/` | transgene isoform discovery: `<id>/<id>_isoforms.{fa,gtf,tsv}` and the IsoQuant / SQANTI3 runs |
| `temp/<exp>/bam/` | round-1 alignments: `<exp>_<sample>_aligned.bam` (all alignments, NanoCount and isoforms) and `_merged_filtered.bam` (primary only) |
| `temp/<exp>/round2/<sample>/`, `temp/<exp>/bam_round2/` | round-2 read ids, pod5 file, basecalls and alignments; `bam_round2/<exp>_<sample>_merged_filtered.bam` feeds every modification output |
| `temp/<exp>/modkit/` | modkit pileups (bedMethyl) |
| `temp/<exp>/uncalled4/` | Uncalled4 alignments, per-read current tables (`convert/`), one PNG per position (`signature_png/`) |
| `temp/<exp>/isoforms/<id>/` | read selection, realignment, IsoQuant run and all isoform tables: `<id>_reads.tsv.gz`, `_junctions.tsv`, `_isoforms.tsv`, `_isoforms.gtf` (for IGV), `_qc.tsv` (reads removed by each filter) |

Deleting `temp/` frees space once the analysis is finished, but gwf then wants to rerun everything, so
keep it while you might rerun steps.
