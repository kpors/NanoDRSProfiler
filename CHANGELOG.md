# Changelog

## 1.0.1 (2026-12-17)

* The test data (`test/data/`) are no longer part of the repository. `test/run_test.sh` takes their
  folder with `--data` (default `test/data/`, now git-ignored); `test/README.md` describes the layout.

## 1.0.0 (2026-12-11): first public release

First release of NanoDRSProfiler (developed in-house before this as isoform_modification).

* One gwf workflow from raw pod5 files to final figures and tables: basecalling and optional WarpDemuX
  demultiplexing, a custom transcriptome with the transgene constructs and their newly found isoforms,
  alignment, NanoCount quantification, IsoQuant isoform and splice-pattern analysis, and RNA modification
  profiling per reference transcript with Dorado/modkit and Uncalled4.
* Two basecalling rounds: round 1 basecalls all reads with `--modified-bases-threshold 0.05` (reference,
  alignment, counts, isoforms); round 2 basecalls again only the reads on `mod_transcript_positions`
  transcripts with threshold 0, and every modification output uses only round-2 calls.
* One run folder per analysis (`new_run.py`), with `results/<experiment>/figures/`,
  `results/<experiment>/quantity/`, `pipeline_info/` (version, configs, tool versions, conda
  environments) and `temp/`.
* Experiments from `config/experiments.yaml` or the Excel sample sheet.
* End-to-end test (`test/`), unit tests (`tests/`) and GitHub Actions CI.
