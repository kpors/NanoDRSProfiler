"""
templates/quantify.py
=====================
Stage 4: transcript quantification with NanoCount.

nanocount     NanoCount_<sample>: name-sort the aligned BAM (with secondaries) to a temp
              file, NanoCount -> <exp>_<sample>_nanocount.tsv, remove the temp BAM
quant_table   QuantTable: all samples -> <exp>_nanocount_est_count.tsv and _tpm.tsv
              (rows = transcripts, columns = samples, missing = 0)
"""
import os
import shlex

from gwf import AnonymousTarget


def nanocount(bam_in, out_tsv, extra_args, conda_env, options):
    """NanoCount on one sample. NanoCount reads all alignments of a read
    together, so the coordinate-sorted aligned BAM is name-sorted first; the
    temp BAM is removed afterwards. The env must provide samtools."""
    out_dir = os.path.dirname(out_tsv)
    tmp_bam = out_tsv + ".namesorted.tmp.bam"

    inputs = {"bam": bam_in}
    outputs = {"tsv": out_tsv}

    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail

    mkdir -p {out_dir}
    trap 'rm -f {tmp_bam}' EXIT

    samtools sort -n -@ {options["cores"]} -o {tmp_bam} {bam_in}
    NanoCount -i {tmp_bam} -o {out_tsv}.tmp {extra_args or ""}
    mv {out_tsv}.tmp {out_tsv}
    rm -f {tmp_bam}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def quant_table(script, samples, tsvs, out_prefix, conda_env, options):
    """Merge the per-sample NanoCount tables into one est_count and one tpm
    table (rows = transcripts, columns = samples in config order, 0 where a
    transcript is missing from a sample's table)."""
    out_dir = os.path.dirname(out_prefix)

    inputs = {"script": script, "tsvs": list(tsvs)}
    outputs = {"est_count": out_prefix + "_est_count.tsv", "tpm": out_prefix + "_tpm.tsv"}

    sample_args = " ".join(f"--sample {shlex.quote(s)} {t}" for s, t in zip(samples, tsvs))
    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail

    mkdir -p {out_dir}
    python {script} {sample_args} --out-prefix {out_prefix}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)
