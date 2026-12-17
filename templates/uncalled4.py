"""
templates/uncalled4.py
======================
Uncalled4 signal alignment and the modification-signature figures.

uncalled4_align        U4Align_<sample>: signal-align the round-2 reads (pod5 + Dorado move table)
convert_region         Convert_<transcript>_<sample>: per-read current around the positions (TSV)
plot_signature         PlotSignature_*: one PNG per position (scripts/plot_modification_signature.py)
signatures_pdf         SignaturesPDF_*: the PNGs of a comparison in one PDF
per_read_current_pdf   PerReadCurrentPDF: per-read current of every sample, one page per position
"""

import os
import shlex
from gwf import AnonymousTarget


def uncalled4_align(sample_name, bam_in, pod5_dir, pod5_inputs, ref_fasta, pore_model, out_dir,
                    conda_env, options):
    """Signal-align one sample's POD5 reads to ref_fasta, guided by the Dorado
    move-table BAM, and produce a sorted+indexed Uncalled4 BAM.

    pod5_inputs: files gwf waits for (split manifest or the pod5 files), since
    a split sample's pod5 folder does not exist until the split job has run."""
    unsorted_bam = os.path.join(out_dir, f"{sample_name}.uncalled4.unsorted.bam")
    sorted_bam = os.path.join(out_dir, f"{sample_name}.uncalled4.bam")

    inputs = {"bam_in": bam_in, "ref_fasta": ref_fasta, "pod5": list(pod5_inputs)}
    outputs = {"bam": sorted_bam, "bai": sorted_bam + ".bai"}

    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail

    mkdir -p {out_dir}

    uncalled4 align \\
        --ref {ref_fasta} \\
        --reads {pod5_dir} \\
        --bam-in {bam_in} \\
        --rna \\
        --pore-model {pore_model} \\
        -p {options["cores"]} \\
        -o {unsorted_bam}

    samtools sort -@ {options["cores"]} -o {sorted_bam} {unsorted_bam}
    samtools index {sorted_bam}
    rm -f {unsorted_bam}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def convert_region(sample_name, bam_in, ref_fasta, region, out_tsv, conda_env, options):
    """Per-read, per-position TSV (current, current_sd, dwell, model_diff, kmer,
    raw-signal start/length) over the +/-WINDOW region, for one sample.
    --tsv-cols takes group-qualified layer names (aln.read_id, dtw.current,
    ...); Uncalled4 always prepends seq.name/seq.pos/seq.strand/aln.id and
    appends seq.kmer, and labels output columns "<group>.<layer>"."""
    out_dir = os.path.dirname(out_tsv)

    inputs = {"bam_in": bam_in, "ref_fasta": ref_fasta}
    outputs = {"tsv": out_tsv}

    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail

    mkdir -p {out_dir}

    uncalled4 convert \\
        --bam-in {bam_in} \\
        --ref {ref_fasta} \\
        --rna \\
        -R {shlex.quote(region)} \\
        --tsv-cols aln.read_id,dtw.current,dtw.current_sd,dtw.dwell,dtw.model_diff,dtw.start,dtw.length \\
        --tsv-out {out_tsv}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def plot_signature(plot_script, convert_test_tsv, convert_control_tsv,
                   ref_fasta, dorado_bam_test, dorado_bam_control,
                   transcript, position, window, out_png, conda_env,
                   options, test_name="test", control_name="control", site_name="", threshold=0.8):
    """The 3-panel modification-signature figure of one position (scripts/plot_modification_signature.py):
    Uncalled4 per-read current, Dorado's 2'-O-methyl probability of the reference base (both over
    +/- window positions) and every Dorado call at the position. Without a control
    (convert_control_tsv / dorado_bam_control None): one sample, no p-values."""
    out_dir = os.path.dirname(out_png)

    inputs = {
        "plot_script": plot_script,
        "convert_test_tsv": convert_test_tsv,
        "convert_control_tsv": convert_control_tsv,
        "dorado_bam_test": dorado_bam_test,
        "dorado_bam_control": dorado_bam_control,
        "ref_fasta": ref_fasta,
    }
    inputs = {k: v for k, v in inputs.items() if v is not None}
    control_args = ""
    if convert_control_tsv is not None:
        control_args = (f"        --convert-control {convert_control_tsv} \\\n"
                        f"        --dorado-bam-control {dorado_bam_control} \\\n"
                        f"        --control-name {shlex.quote(control_name)} \\\n")
    outputs = {"png": out_png}

    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail

    mkdir -p {out_dir}

    python {plot_script} \\
{control_args}        --convert-test {convert_test_tsv} \\
        --ref-fasta {ref_fasta} \\
        --dorado-bam-test {dorado_bam_test} \\
        --transcript {shlex.quote(transcript)} \\
        --position {position} \\
        --window {window} \\
        --test-name {shlex.quote(test_name)} \\
        --site-name {shlex.quote(str(site_name))} \\
        --threshold {threshold} \\
        --out {out_png}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def signatures_pdf(script, pngs, out_pdf, conda_env, options):
    """All signature PNGs of one comparison in one PDF (one figure per page)."""
    out_dir = os.path.dirname(out_pdf)

    inputs = {"script": script, "pngs": list(pngs)}
    outputs = {"pdf": out_pdf}

    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail

    mkdir -p {out_dir}

    python {script} --out {out_pdf} {" ".join(pngs)}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def per_read_current_pdf(script, samples, ks_pairs, sites_json, convert_tsvs, out_pdf, conda_env, options):
    """One PDF per experiment: one page per position with the per-read current
    of every sample. ks_pairs: [(sample, reference)] for the KS annotations."""
    out_dir = os.path.dirname(out_pdf)

    inputs = {"script": script, "sites_json": sites_json, "convert": list(convert_tsvs)}
    outputs = {"pdf": out_pdf}

    sample_args = " ".join(f"--sample {shlex.quote(s)}" for s in samples)
    ks_args = " ".join(f"--ks {shlex.quote(f'{s}={r}')}" for s, r in ks_pairs)
    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail

    mkdir -p {out_dir}

    python {script} {sample_args} {ks_args} \\
        --positions-json {sites_json} \\
        --out {out_pdf}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)
