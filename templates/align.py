"""
templates/align.py
==================
Stage 3: align each sample's unaligned BAM to the experiment reference.

dorado_align            Align_<sample>: dorado aligner --mm2-opts "<align.mm2_opts>", all tags
                        (MM/ML, mv, pt) kept, sorted + indexed -> <exp>_<sample>_aligned.bam
filter_primary_mapped   Filter_<sample>: samtools view -F 2308 (primary mapped reads)
                        -> <exp>_<sample>_merged_filtered.bam
"""
import os

from gwf import AnonymousTarget


def dorado_align(calls_bam, ref_fasta, dorado_bin, mm2_opts, bam_out, conda_env, options):
    """Align one sample's basecalls with Dorado's built-in minimap2. With the
    default -N 10 the BAM keeps secondary alignments (NanoCount needs them);
    Dorado copies the read tags (MM/ML, mv, pt, ...) into the aligned records."""
    out_dir = os.path.dirname(bam_out)
    unsorted_bam = bam_out + ".unsorted.bam"

    inputs = {"calls_bam": calls_bam, "ref_fasta": ref_fasta, "fai": ref_fasta + ".fai"}
    outputs = {"bam": bam_out, "bai": bam_out + ".bai"}

    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail

    mkdir -p {out_dir}

    {dorado_bin} aligner {ref_fasta} {calls_bam} \\
        -t {options["cores"]} \\
        --mm2-opts "{mm2_opts}" \\
        > {unsorted_bam}

    samtools sort -@ {options["cores"]} -o {bam_out}.tmp.bam {unsorted_bam}
    mv {bam_out}.tmp.bam {bam_out}
    samtools index {bam_out}
    rm -f {unsorted_bam}
    samtools flagstat {bam_out}
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def filter_primary_mapped(bam_in, bam_out, exclude_flags, conda_env, options):
    """Keep only primary mapped reads (drop unmapped, secondary and
    supplementary alignments with the default flags 2308). All tags (moves,
    MM/ML) are kept, so the output works for both modkit and uncalled4."""
    out_dir = os.path.dirname(bam_out)

    inputs = {"bam": bam_in}
    outputs = {"bam": bam_out, "bai": bam_out + ".bai"}

    spec = f"""
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate {conda_env}
    set -euo pipefail

    mkdir -p {out_dir}

    samtools view -@ {options["cores"]} -b -F {exclude_flags} -o {bam_out}.tmp.bam {bam_in}
    mv {bam_out}.tmp.bam {bam_out}
    samtools index {bam_out}

    echo "reads in:  $(samtools view -c {bam_in})"
    echo "reads out: $(samtools view -c {bam_out})"
    """

    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)
